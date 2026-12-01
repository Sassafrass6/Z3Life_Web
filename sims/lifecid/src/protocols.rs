//! Measurement protocols (one JSON line per replica).
//!
//! sweep  quench from a random initial state, run to tau_max updates per cell or absorption.
//!        Channels averaged in log-spaced tau bins: chi (activity) and rho (live density), plus
//!        rho_A, rho_B, rho_C for RPS2. At log-spaced snapshot times: static estimators, their
//!        site-shuffled nulls (R = K / K_shuf), and (binary rules) the space-time model against
//!        the exact rate chi h2(alpha).
//!        Serves the survey, fine sweeps, survival fractions, stationary values (beta),
//!        critical decay (delta, alpha_c from the drift of delta_eff) and relaxation times.
//! fluct  stationary fluctuations: after burn-in, the channels every `stride` steps and a
//!        static estimator of a W x W window every `est_every` updates per cell.

use crate::cpu::Grid;
use crate::engine::{drive, Backend, Event, Model, Plan, Replica};
use crate::rps::Rps2;
use crate::estimators::{h2, site_shuffle, st9, Static};
use crate::gpu::{Gpu, GpuBatch};
use crate::philox::effective_prob;
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub fn geomspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n == 1 {
        return vec![b];
    }
    (0..n).map(|i| (a.ln() + (b.ln() - a.ln()) * i as f64 / (n - 1) as f64).exp()).collect()
}

/// Splits replicas into batches of equal L and model kind that fit the backend.
pub fn batches(reps: &[Replica], gpu: Option<&Gpu>, max_cells: u64) -> Vec<(bool, Vec<usize>)> {
    let mut by: BTreeMap<(usize, u8), Vec<usize>> = BTreeMap::new();
    for (i, r) in reps.iter().enumerate() {
        by.entry((r.l, r.model.kind() as u8)).or_default().push(i);
    }
    let mut out = vec![];
    for ((l, _), idx) in by.into_iter().rev() {
        let planes = reps[idx[0]].model.kind().planes() as u64;
        let use_gpu = gpu.is_some() && GpuBatch::words_per_rep_ok(l);
        let cap_bytes = gpu.map(|g| g.max_buffer_bytes()).unwrap_or(u64::MAX);
        let cells = (l * l) as u64;
        let per = ((max_cells / cells).max(1)).min(if use_gpu { (cap_bytes * 8 / (cells * planes)).max(1) } else { 64 }) as usize;
        for ch in idx.chunks(per) {
            out.push((use_gpu, ch.to_vec()));
        }
    }
    out
}

/// Channel names of the per-step counts.
fn channels(m: &Model) -> &'static [&'static str] {
    match m {
        Model::LifeLike { .. } => &["chi", "rho"],
        Model::Rps2(_) => &["chi", "rho", "rho_A", "rho_B", "rho_C"],
    }
}

fn channel_values(m: &Model, c: &[u64; 4], n: f64) -> Vec<f64> {
    match m {
        Model::LifeLike { .. } => vec![c[0] as f64 / n, c[1] as f64 / n],
        Model::Rps2(_) => vec![c[0] as f64 / n, (c[1] + c[2] + c[3]) as f64 / n, c[1] as f64 / n, c[2] as f64 / n, c[3] as f64 / n],
    }
}

pub fn key_of_rep(r: &Replica) -> String {
    let extra = match r.model {
        Model::LifeLike { d0, .. } => format!("d0={}", json!(d0)),
        Model::Rps2(m) => format!("init={}", json!(m.init)),
    };
    let ta = r.time_alpha.map(|x| format!("|ta={}", json!(x))).unwrap_or_default();
    format!("{}|{}|a={}{}|L={}|seed={}", r.model.label(), extra, json!(r.alpha), ta, r.l, r.seed)
}

pub fn rep_json(r: &Replica) -> Map<String, Value> {
    let mut m = Map::new();
    m.insert("key".into(), json!(key_of_rep(r)));
    m.insert("rule".into(), json!(r.model.name()));
    m.insert("bs".into(), json!(r.model.label()));
    match r.model {
        Model::LifeLike { d0, .. } => {
            m.insert("d0".into(), json!(d0));
        }
        Model::Rps2(p) => {
            m.insert("w".into(), json!(p.w));
            m.insert("init".into(), json!(p.init));
        }
    }
    m.insert("alpha".into(), json!(r.alpha));
    m.insert("alpha_eff".into(), json!(effective_prob(r.alpha)));
    if let Some(ta) = r.time_alpha {
        // tau = time_alpha * steps; updates per cell = alpha_eff * steps
        m.insert("time_alpha".into(), json!(ta));
    }
    if let Some(pl) = r.alpha_plane {
        m.insert("alpha_plane".into(), json!(pl));
    }
    m.insert("L".into(), json!(r.l));
    m.insert("seed".into(), json!(r.seed));
    m
}

pub fn done_keys(path: &str, protocol: &str) -> HashSet<String> {
    let mut s = HashSet::new();
    if let Ok(txt) = std::fs::read_to_string(path) {
        for line in txt.lines() {
            if let Ok(v) = serde_json::from_str::<Value>(line) {
                if v["protocol"] == protocol {
                    if let Some(k) = v["key"].as_str() {
                        s.insert(k.to_string());
                    }
                }
            }
        }
    }
    s
}

fn append(path: &str, v: &Value) {
    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(path).expect("open output");
    writeln!(f, "{}", v).unwrap();
}

#[derive(Clone)]
pub struct EstOpts {
    pub estimators: Vec<Static>,
    pub shuffle: bool,
    pub st: bool,
}

/// Static estimators of one frame (+ shuffled nulls); row-major symbols 0..m.
fn frame_estimates(x: &[u8], l: usize, m: usize, opts: &EstOpts, shuf_seed: u64) -> (Map<String, Value>, Map<String, Value>) {
    let mut k = Map::new();
    let mut ks = Map::new();
    let occupied = x.iter().filter(|&&v| v != 0).count();
    let sh = if opts.shuffle && occupied > 0 && occupied < x.len() { Some(site_shuffle(x, shuf_seed)) } else { None };
    for e in &opts.estimators {
        k.insert(e.name().into(), json!(e.normalised_m(x, l, m)));
        if let Some(s) = &sh {
            ks.insert(e.name().into(), json!(e.normalised_m(s, l, m)));
        }
    }
    (k, ks)
}

// ======================================================================== sweep
pub struct SweepOpts {
    pub tau_max: f64,
    pub n_bins: usize,
    pub n_snaps: usize,
    /// extra frames evenly spaced in tau over [late_from * tau_max, tau_max]; their estimator
    /// values are averaged into `late_est` (frames after absorption count as the frozen state)
    pub late_snaps: usize,
    pub late_from: f64,
    /// RPS2: classify every change between each primary frame and the next step (rps::classify_events)
    pub events: bool,
    /// count isolated 2x2 blocks on every primary frame (and the frozen final frame)
    pub blocks: bool,
    pub est: EstOpts,
    pub max_cells: u64,
}

struct SweepAcc {
    sums: Vec<Vec<f64>>, // [channel][bin]
    cnt: Vec<u64>,
    absorbed: Option<u32>,
    last: Vec<f64>,
    frames: Vec<Value>,
    final_frame: Option<Value>,
}

pub fn run_sweep(reps: &[Replica], gpu: Option<&Gpu>, opts: &SweepOpts, out: &str) {
    let edges = geomspace(1.0, opts.tau_max, opts.n_bins + 1);
    let snap_taus = geomspace(1.0, opts.tau_max, opts.n_snaps.max(1));
    if opts.est.st && reps.iter().any(|r| matches!(r.model, Model::Rps2(_))) {
        eprintln!("[sweep] note: the space-time model (--st) is implemented for binary rules only; skipped for RPS2");
    }
    for (use_gpu, idx) in batches(reps, gpu, opts.max_cells) {
        let br: Vec<Replica> = idx.iter().map(|&i| reps[i].clone()).collect();
        let l = br[0].l;
        let n = (l * l) as f64;
        let model0 = br[0].model;
        let chans = channels(&model0);
        let st_on = opts.est.st && matches!(model0, Model::LifeLike { .. });
        let ev_on = opts.events && matches!(model0, Model::Rps2(_));
        let pair_on = st_on || ev_on;
        let blocks_on = opts.blocks;
        let t0 = Instant::now();
        let mut be = Backend::new(if use_gpu { gpu } else { None }, &br, 0);
        let alphas: Vec<f64> = br.iter().map(|r| effective_prob(r.alpha)).collect();
        // time scale: tau = talpha * steps (= updates per cell unless --time-alpha fixes a common scale)
        let talphas: Vec<f64> = br.iter().map(|r| r.time_alpha.unwrap_or(effective_prob(r.alpha))).collect();
        let mut primary: Vec<HashSet<u32>> = vec![];
        let mut lates: Vec<Vec<u32>> = vec![];
        let plans: Vec<Plan> = talphas
            .iter()
            .map(|&a| {
                let n_steps = (opts.tau_max / a).ceil() as u32;
                let mut prim: Vec<u32> = if opts.n_snaps == 0 {
                    vec![]
                } else {
                    snap_taus.iter().map(|&tau| ((tau / a).round() as u32).max(1).min(n_steps)).collect()
                };
                let mut late: Vec<u32> = (0..opts.late_snaps)
                    .map(|k| {
                        let f = if opts.late_snaps == 1 { 1.0 } else { k as f64 / (opts.late_snaps - 1) as f64 };
                        let tau = opts.tau_max * (opts.late_from + (1.0 - opts.late_from) * f);
                        ((tau / a).round() as u32).max(1).min(n_steps)
                    })
                    .collect();
                late.dedup();
                prim.extend(late.iter().copied());
                lates.push(late);
                prim.sort();
                prim.dedup();
                let mut s: Vec<u32> = prim.clone();
                if pair_on {
                    s.extend(prim.iter().map(|&x| x + 1).filter(|&x| x <= n_steps));
                }
                s.sort();
                s.dedup();
                primary.push(prim.into_iter().collect());
                Plan { n_steps, snaps: s, stop_on_absorb: true }
            })
            .collect();
        let accs: Vec<Mutex<SweepAcc>> = br
            .iter()
            .map(|_| {
                Mutex::new(SweepAcc {
                    sums: vec![vec![0.0; opts.n_bins]; chans.len()],
                    cnt: vec![0; opts.n_bins],
                    absorbed: None,
                    last: vec![0.0; chans.len()],
                    frames: vec![],
                    final_frame: None,
                })
            })
            .collect();
        let pending: Mutex<HashMap<(usize, u32), Vec<u8>>> = Mutex::new(HashMap::new());
        let backend_name = be.name();
        rayon::scope(|s| {
            let accs = &accs;
            let pending = &pending;
            let primary = &primary;
            let alphas = &alphas;
            let talphas = &talphas;
            let edges = &edges;
            let br = &br;
            drive(
                &mut be,
                &plans,
                |i, t, c| {
                    let tau = talphas[i] * t as f64;
                    let v = channel_values(&br[i].model, c, n);
                    let mut a = accs[i].lock().unwrap();
                    if tau >= 1.0 && tau <= opts.tau_max {
                        let b = edges.partition_point(|&e| e <= tau).saturating_sub(1).min(opts.n_bins - 1);
                        for (q, &x) in v.iter().enumerate() {
                            a.sums[q][b] += x;
                        }
                        a.cnt[b] += 1;
                    }
                    a.last = v;
                },
                |ev| {
                    let (i, t, snap, is_final) = match ev {
                        Event::Snap { rep, t, snap } => (rep, t, snap, false),
                        Event::Absorbed { rep, t, snap } => (rep, t, snap, true),
                    };
                    if is_final {
                        accs[i].lock().unwrap().absorbed = Some(t);
                    }
                    let est = opts.est.clone();
                    let model = br[i].model;
                    let alpha = alphas[i];
                    let ta = talphas[i];
                    let want_static = is_final || primary[i].contains(&t);
                    let want_pair = pair_on && !is_final && t > 0 && primary[i].contains(&(t - 1));
                    let x = snap.to_bytes();
                    // pairing is done here, in snapshot order, so no job can miss its partner
                    let prev = if want_pair { pending.lock().unwrap().remove(&(i, t - 1)) } else { None };
                    if want_static && pair_on && !is_final {
                        pending.lock().unwrap().insert((i, t), x.clone());
                    }
                    s.spawn(move |_| {
                        if let (true, Some(prev), Model::Rps2(_)) = (want_pair, prev.as_ref(), model) {
                            let c = crate::rps::classify_events(prev, &x, l);
                            let ev: Map<String, Value> = crate::rps::EVENT_NAMES.iter().zip(c.iter()).map(|(k, v)| (k.to_string(), json!(v))).collect();
                            let mut a = accs[i].lock().unwrap();
                            if let Some(fr) = a.frames.iter_mut().find(|f| f["t"] == t - 1) {
                                fr["events"] = Value::Object(ev);
                            } else {
                                a.frames.push(json!({"t": t - 1, "events": ev}));
                            }
                        }
                        if let (true, Some(prev), Model::LifeLike { rule, .. }) = (want_pair, prev, model) {
                            let pg = Grid::from_bytes(l, &prev);
                            let chi = crate::cpu::unstable_mask(&pg, &rule).popcount() as f64 / n;
                            let (h, reg) = st9(&prev, &x, l, 0);
                            let mut a = accs[i].lock().unwrap();
                            if let Some(fr) = a.frames.iter_mut().find(|f| f["t"] == t - 1) {
                                fr["st9"] = json!(h);
                                fr["st9_regret"] = json!(reg);
                                fr["st_exact"] = json!(chi * h2(alpha));
                            } else {
                                a.frames.push(json!({"t": t - 1, "st9": h, "st9_regret": reg, "st_exact": chi * h2(alpha)}));
                            }
                        }
                        if want_static {
                            let chi = snap.unstable(&model) as f64 / n;
                            let pops = snap.populations();
                            let (k, ks) = frame_estimates(&x, l, model.alphabet(), &est, 0xC0FFEE ^ (i as u64) << 40 ^ t as u64);
                            let mut fr = json!({"t": t, "tau": ta * t as f64, "updates_per_cell": alpha * t as f64, "rho": pops.iter().sum::<u64>() as f64 / n, "chi": chi, "K": k});
                            if blocks_on {
                                fr["blocks"] = json!(crate::rps::count_isolated_blocks(&x, l));
                            }
                            if pops.len() == 3 {
                                fr["rho_ABC"] = json!(pops.iter().map(|&p| p as f64 / n).collect::<Vec<_>>());
                            }
                            if !ks.is_empty() {
                                fr["K_shuf"] = Value::Object(ks);
                            }
                            let mut a = accs[i].lock().unwrap();
                            if is_final {
                                fr["final"] = json!(true);
                                a.final_frame = Some(fr);
                            } else if let Some(ex) = a.frames.iter_mut().find(|f| f["t"] == t) {
                                for (kk, vv) in fr.as_object().unwrap() {
                                    ex[kk] = vv.clone();
                                }
                            } else {
                                a.frames.push(fr);
                            }
                        }
                    });
                },
            );
        });
        let secs = t0.elapsed().as_secs_f64();
        for (i, r) in br.iter().enumerate() {
            let mut a = accs[i].lock().unwrap();
            let abs_tau = a.absorbed.map(|t| talphas[i] * t as f64);
            let mut m = rep_json(r);
            m.insert("protocol".into(), json!("sweep"));
            m.insert("backend".into(), json!(backend_name));
            m.insert("tau_max".into(), json!(opts.tau_max));
            m.insert("absorbed_step".into(), json!(a.absorbed));
            m.insert("absorbed_tau".into(), json!(abs_tau));
            m.insert("tau_edges".into(), json!(edges));
            for (q, name) in chans.iter().enumerate() {
                let v: Vec<Value> = (0..opts.n_bins)
                    .map(|b| {
                        if a.cnt[b] > 0 {
                            json!(a.sums[q][b] / a.cnt[b] as f64)
                        } else if abs_tau.map_or(false, |ta| ta <= edges[b + 1]) {
                            // frozen: activity 0, populations as at absorption
                            json!(if q == 0 { 0.0 } else { a.last[q] })
                        } else {
                            Value::Null
                        }
                    })
                    .collect();
                m.insert((*name).into(), Value::Array(v));
            }
            a.frames.sort_by_key(|f| f["t"].as_u64().unwrap_or(0));
            if !lates[i].is_empty() {
                // late-window averages of every static estimator ("final state")
                let mut le = Map::new();
                for e in &opts.est.estimators {
                    let mut vals: Vec<f64> = vec![];
                    let mut n_final = 0;
                    for &t in &lates[i] {
                        if a.absorbed.map_or(false, |ta| t > ta) {
                            if let Some(v) = a.final_frame.as_ref().and_then(|f| f["K"][e.name()].as_f64()) {
                                vals.push(v);
                                n_final += 1;
                            }
                        } else if let Some(v) = a.frames.iter().find(|f| f["t"] == t).and_then(|f| f["K"][e.name()].as_f64()) {
                            vals.push(v);
                        }
                    }
                    if !vals.is_empty() {
                        let mean = vals.iter().sum::<f64>() / vals.len() as f64;
                        let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / vals.len() as f64).sqrt();
                        le.insert(e.name().into(), json!({"mean": mean, "sd": sd, "n": vals.len(), "n_frozen": n_final}));
                    }
                }
                m.insert("late_est".into(), Value::Object(le));
                if blocks_on {
                    // isolated 2x2 blocks per 1000 cells over the late frames (frozen state after absorption)
                    let mut sums = [0f64; 21];
                    let mut nf = 0usize;
                    for &t in &lates[i] {
                        let fr = if a.absorbed.map_or(false, |ta| t > ta) { a.final_frame.as_ref() } else { a.frames.iter().find(|f| f["t"] == t) };
                        if let Some(b) = fr.and_then(|f| f.get("blocks")).and_then(|b| b.as_array()) {
                            nf += 1;
                            for q in 0..21 {
                                sums[q] += b[q].as_f64().unwrap_or(0.0);
                            }
                        }
                    }
                    if nf > 0 {
                        let per = 1000.0 / n / nf as f64;
                        m.insert(
                            "late_blocks".into(),
                            json!({"per_1000": sums[..6].iter().map(|v| v * per).collect::<Vec<_>>(),
                                   "labels": ["total", "pure A", "pure B", "pure C", "stable mixed", "unstable mixed"],
                                   "comp_per_1000": sums[6..].iter().map(|v| v * per).collect::<Vec<_>>(),
                                   "comp_labels": crate::rps::BLOCK_COMP_LABELS, "frames": nf}),
                        );
                    }
                }
                if ev_on {
                    // summed event counts over the late-window frame pairs (none after absorption)
                    let mut sums = [0u64; 20];
                    let mut pairs = 0u64;
                    for &t in &lates[i] {
                        if let Some(ev) = a.frames.iter().find(|f| f["t"] == t).and_then(|f| f.get("events")) {
                            pairs += 1;
                            for (q, k) in crate::rps::EVENT_NAMES.iter().enumerate() {
                                sums[q] += ev[*k].as_u64().unwrap_or(0);
                            }
                        }
                    }
                    let mut le2: Map<String, Value> = crate::rps::EVENT_NAMES.iter().zip(sums.iter()).map(|(k, v)| (k.to_string(), json!(v))).collect();
                    le2.insert("pairs".into(), json!(pairs));
                    m.insert("late_events".into(), Value::Object(le2));
                }
                m.insert("late_steps".into(), json!(lates[i]));
            }
            m.insert("frames".into(), Value::Array(std::mem::take(&mut a.frames)));
            if let Some(f) = a.final_frame.take() {
                m.insert("final".into(), f);
            }
            m.insert("batch_seconds".into(), json!(secs));
            m.insert("batch_size".into(), json!(br.len()));
            append(out, &Value::Object(m));
        }
        let surv = accs.iter().filter(|a| a.lock().unwrap().absorbed.is_none()).count();
        eprintln!("[sweep] {} L={l} batch of {} on {backend_name}: {:.1}s, {surv}/{} active at the end", model0.name(), br.len(), secs, br.len());
    }
}

// ======================================================================== fluct
pub struct FluctOpts {
    pub burn_tau: f64,
    pub run_tau: f64,
    pub stride: u32,
    pub window: usize,
    pub est_every_tau: f64,
    pub estimators: Vec<Static>,
    pub max_cells: u64,
}

struct FluctAcc {
    series: Vec<Vec<f32>>,
    est: BTreeMap<u32, Map<String, Value>>,
    died: Option<u32>,
}

pub fn run_fluct(reps: &[Replica], gpu: Option<&Gpu>, opts: &FluctOpts, out: &str) {
    for (use_gpu, idx) in batches(reps, gpu, opts.max_cells) {
        let br: Vec<Replica> = idx.iter().map(|&i| reps[i].clone()).collect();
        let l = br[0].l;
        let n = (l * l) as f64;
        let w = opts.window.min(l);
        let chans = channels(&br[0].model);
        let t0 = Instant::now();
        let mut be = Backend::new(if use_gpu { gpu } else { None }, &br, 1);
        let backend_name = be.name();
        let alphas: Vec<f64> = br.iter().map(|r| r.time_alpha.unwrap_or(effective_prob(r.alpha))).collect();
        let burns: Vec<u32> = alphas.iter().map(|&a| (opts.burn_tau / a).ceil() as u32).collect();
        let plans: Vec<Plan> = alphas
            .iter()
            .zip(&burns)
            .map(|(&a, &burn)| {
                let run = (opts.run_tau / a).ceil() as u32;
                let every = ((opts.est_every_tau / a).round() as u32).max(1);
                let snaps = if opts.estimators.is_empty() { vec![] } else { (0..=run / every).map(|k| burn + k * every).collect() };
                Plan { n_steps: burn + run, snaps, stop_on_absorb: true }
            })
            .collect();
        let accs: Vec<Mutex<FluctAcc>> = br
            .iter()
            .map(|_| Mutex::new(FluctAcc { series: vec![vec![]; chans.len()], est: BTreeMap::new(), died: None }))
            .collect();
        rayon::scope(|s| {
            let accs = &accs;
            let burns = &burns;
            let br = &br;
            drive(
                &mut be,
                &plans,
                |i, t, c| {
                    if t >= burns[i] && (t - burns[i]) % opts.stride == 0 {
                        let v = channel_values(&br[i].model, c, n);
                        let mut a = accs[i].lock().unwrap();
                        for (q, x) in v.into_iter().enumerate() {
                            a.series[q].push(x as f32);
                        }
                    }
                },
                |ev| match ev {
                    Event::Absorbed { rep, t, .. } => accs[rep].lock().unwrap().died = Some(t),
                    Event::Snap { rep, t, snap } => {
                        let ests = opts.estimators.clone();
                        let m = br[rep].model.alphabet();
                        s.spawn(move |_| {
                            let x = snap.to_bytes();
                            let mut win = Vec::with_capacity(w * w);
                            for r in 0..w {
                                win.extend_from_slice(&x[r * l..r * l + w]);
                            }
                            let mut mm = Map::new();
                            for e in &ests {
                                mm.insert(e.name().into(), json!(e.normalised_m(&win, w, m)));
                            }
                            accs[rep].lock().unwrap().est.insert(t, mm);
                        });
                    }
                },
            );
        });
        let secs = t0.elapsed().as_secs_f64();
        for (i, r) in br.iter().enumerate() {
            let mut a = accs[i].lock().unwrap();
            let mut m = rep_json(r);
            m.insert("protocol".into(), json!("fluct"));
            m.insert("backend".into(), json!(backend_name));
            m.insert("burn_steps".into(), json!(burns[i]));
            m.insert("stride_steps".into(), json!(opts.stride));
            m.insert("died_step".into(), json!(a.died));
            for (q, name) in chans.iter().enumerate() {
                m.insert(format!("{name}_series"), json!(std::mem::take(&mut a.series[q])));
            }
            m.insert("window".into(), json!(w));
            let ts: Vec<u32> = a.est.keys().copied().collect();
            m.insert("est_steps".into(), json!(ts));
            for e in &opts.estimators {
                let v: Vec<Value> = a.est.values().map(|mm| mm[e.name()].clone()).collect();
                m.insert(format!("est_{}_series", e.name()), Value::Array(v));
            }
            m.insert("batch_seconds".into(), json!(secs));
            append(out, &Value::Object(m));
        }
        eprintln!("[fluct] {} L={l} batch of {} on {backend_name}: {:.1}s", br[0].model.name(), br.len(), secs);
    }
}

// ======================================================================== persist
/// Coexistence test: after a burn-in, the births of one species X are switched off (w_X = 0, the
/// other two weights rescaled) and the time until X dies out is measured. X keeps its cells, its
/// Life survival and its attack. Runs stop at extinction, when the lattice freezes, or at max_tau.
pub struct PersistOpts {
    pub burn_tau: f64,
    pub max_tau: f64,
    pub max_cells: u64,
}

pub fn run_persist(items: &[(Replica, usize)], gpu: Option<&Gpu>, opts: &PersistOpts, out: &str) {
    let reps: Vec<Replica> = items.iter().map(|x| x.0.clone()).collect();
    for (use_gpu, idx) in batches(&reps, gpu, opts.max_cells) {
        let br: Vec<Replica> = idx.iter().map(|&i| reps[i].clone()).collect();
        let drop: Vec<usize> = idx.iter().map(|&i| items[i].1).collect();
        let l = br[0].l;
        let n = (l * l) as f64;
        let t0 = Instant::now();
        // the burn-in does not depend on X: equal keys give the three X the same burned-in state
        let mut be = Backend::new(if use_gpu { gpu } else { None }, &br, 4);
        let backend_name = be.name();
        let r = br.len();
        let alphas: Vec<f64> = br.iter().map(|x| effective_prob(x.alpha)).collect();
        let burn: Vec<u32> = alphas.iter().map(|&a| (opts.burn_tau / a).ceil() as u32).collect();
        let maxs: Vec<u32> = alphas.iter().map(|&a| (opts.max_tau / a).ceil() as u32).collect();
        let mut switched = vec![false; r];
        let mut done = vec![false; r];
        let mut last = vec![[0u64; 4]; r];
        let mut at_switch = vec![[0u64; 4]; r];
        let mut froze: Vec<Option<u32>> = vec![None; r];
        let mut ext: Vec<Option<u32>> = vec![None; r];
        let mut t: u32 = 0;
        while done.iter().any(|d| !d) {
            let mut next = u32::MAX;
            for i in (0..r).filter(|&i| !done[i]) {
                next = next.min(if switched[i] { burn[i] + maxs[i] } else { burn[i] });
            }
            let k = next.saturating_sub(t).clamp(1, crate::gpu::MAX_BLOCK);
            let counts = be.step_block(k);
            for (j, row) in counts.iter().enumerate() {
                let tj = t + j as u32;
                for i in 0..r {
                    if done[i] {
                        continue;
                    }
                    let c = row[i];
                    last[i] = c;
                    if switched[i] && tj >= burn[i] && c[1 + drop[i]] == 0 {
                        ext[i] = Some(tj - burn[i]);
                        done[i] = true;
                    } else if c[0] == 0 {
                        froze[i] = Some(tj);
                        done[i] = true;
                    } else if switched[i] && tj >= burn[i] + maxs[i] {
                        done[i] = true;
                    }
                }
            }
            t += k;
            for i in 0..r {
                if done[i] {
                    be.finish(i);
                } else if !switched[i] && t >= burn[i] {
                    let Model::Rps2(m) = br[i].model else { panic!("persist needs an RPS rule") };
                    let mut w = m.w;
                    w[drop[i]] = 0.0;
                    let s: f64 = w.iter().sum();
                    let m2 = Rps2 { w: w.map(|x| x / s), ..m };
                    be.set_rps2_model(i, &m2, br[i].alpha);
                    at_switch[i] = last[i];
                    switched[i] = true;
                }
            }
        }
        let secs = t0.elapsed().as_secs_f64();
        for (i, rp) in br.iter().enumerate() {
            let Model::Rps2(m) = rp.model else { unreachable!() };
            let mut mm = rep_json(rp);
            mm.insert("protocol".into(), json!("persist"));
            mm.insert("key".into(), json!(format!("{}|drop={}", key_of_rep(rp), drop[i])));
            mm.insert("drop".into(), json!(["A", "B", "C"][drop[i]]));
            mm.insert("backend".into(), json!(backend_name));
            mm.insert("burn_tau".into(), json!(opts.burn_tau));
            mm.insert("max_tau".into(), json!(opts.max_tau));
            mm.insert("froze_in_burn".into(), json!(froze[i].map_or(false, |f| f < burn[i])));
            mm.insert("froze_tau_after".into(), json!(froze[i].filter(|&f| f >= burn[i]).map(|f| (f - burn[i]) as f64 * alphas[i])));
            mm.insert("ext_tau".into(), json!(ext[i].map(|e| e as f64 * alphas[i])));
            mm.insert("censored".into(), json!(ext[i].is_none() && froze[i].is_none()));
            mm.insert("pops_at_switch".into(), json!([at_switch[i][1] as f64 / n, at_switch[i][2] as f64 / n, at_switch[i][3] as f64 / n]));
            mm.insert("chi_at_switch".into(), json!(at_switch[i][0] as f64 / n));
            let _ = m;
            append(out, &Value::Object(mm));
        }
        let ne = ext.iter().filter(|e| e.is_some()).count();
        eprintln!("[persist] L={l} batch of {r} on {backend_name}: {secs:.1}s, {ne} extinctions, {} froze", froze.iter().filter(|f| f.is_some()).count());
    }
}

// ======================================================================== coexist
/// Coexistence time with inherited births (RPS2+inh): from the start, record when each species dies out
/// (permanent with inherited births). Runs stop when one species is left, when the lattice freezes,
/// or at max_tau.
pub fn run_coexist(reps: &[Replica], gpu: Option<&Gpu>, max_tau: f64, max_cells: u64, out: &str) {
    for (use_gpu, idx) in batches(reps, gpu, max_cells) {
        let br: Vec<Replica> = idx.iter().map(|&i| reps[i].clone()).collect();
        let l = br[0].l;
        let n = (l * l) as f64;
        let t0 = Instant::now();
        let mut be = Backend::new(if use_gpu { gpu } else { None }, &br, 5);
        let backend_name = be.name();
        let r = br.len();
        let alphas: Vec<f64> = br.iter().map(|x| effective_prob(x.alpha)).collect();
        let maxs: Vec<u32> = alphas.iter().map(|&a| (max_tau / a).ceil() as u32).collect();
        let mut done = vec![false; r];
        let mut ext: Vec<[Option<u32>; 3]> = vec![[None; 3]; r];
        let mut froze: Vec<Option<u32>> = vec![None; r];
        let mut first = vec![[0u64; 4]; r];
        let mut last = vec![[0u64; 4]; r];
        let mut t: u32 = 0;
        while done.iter().any(|d| !d) {
            let next = (0..r).filter(|&i| !done[i]).map(|i| maxs[i]).min().unwrap();
            let k = next.saturating_sub(t).clamp(1, crate::gpu::MAX_BLOCK);
            let counts = be.step_block(k);
            for (j, row) in counts.iter().enumerate() {
                let tj = t + j as u32;
                for i in 0..r {
                    if done[i] {
                        continue;
                    }
                    let c = row[i];
                    if tj == 0 {
                        first[i] = c;
                    }
                    last[i] = c;
                    for x in 0..3 {
                        if ext[i][x].is_none() && c[1 + x] == 0 {
                            ext[i][x] = Some(tj);
                        }
                    }
                    let alive = (0..3).filter(|&x| c[1 + x] > 0).count();
                    if alive <= 1 {
                        done[i] = true;
                    } else if c[0] == 0 {
                        froze[i] = Some(tj);
                        done[i] = true;
                    } else if tj >= maxs[i] {
                        done[i] = true;
                    }
                }
            }
            t += k;
            for i in 0..r {
                if done[i] {
                    be.finish(i);
                }
            }
        }
        let secs = t0.elapsed().as_secs_f64();
        for (i, rp) in br.iter().enumerate() {
            let a = alphas[i];
            let et: Vec<Option<f64>> = ext[i].iter().map(|e| e.map(|v| v as f64 * a)).collect();
            // first extinction among species present at the start
            let present: Vec<usize> = (0..3).filter(|&x| first[i][1 + x] > 0).collect();
            let firstx = present.iter().filter_map(|&x| ext[i][x].map(|v| (v, x))).min();
            let mut mm = rep_json(rp);
            mm.insert("protocol".into(), json!("coexist"));
            mm.insert("backend".into(), json!(backend_name));
            mm.insert("max_tau".into(), json!(max_tau));
            mm.insert("ext_tau".into(), json!(et));
            mm.insert("first_ext_tau".into(), json!(firstx.map(|(v, _)| v as f64 * a)));
            mm.insert("first_ext_species".into(), json!(firstx.map(|(_, x)| ["A", "B", "C"][x])));
            mm.insert("froze_tau".into(), json!(froze[i].map(|f| f as f64 * a)));
            mm.insert("species_at_start".into(), json!(present.len()));
            mm.insert("pops_start".into(), json!([first[i][1] as f64 / n, first[i][2] as f64 / n, first[i][3] as f64 / n]));
            mm.insert("pops_end".into(), json!([last[i][1] as f64 / n, last[i][2] as f64 / n, last[i][3] as f64 / n]));
            append(out, &Value::Object(mm));
        }
        let nf = ext.iter().filter(|e| e.iter().any(|x| x.is_some())).count();
        eprintln!("[coexist] L={l} batch of {r} on {backend_name}: {secs:.1}s, {nf} runs lost a species, {} froze", froze.iter().filter(|f| f.is_some()).count());
    }
}

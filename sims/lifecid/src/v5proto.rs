//! Protocols for TriLife v5 (see v5.rs).
//!
//! `v5sweep`: whole-triangle alpha sweep. One JSON line per replica (point w, alpha, seed) with
//!   * log-binned tau series of chi (unstable fraction), act (changed cells per cell and step) and the
//!     six type densities;
//!   * absorption (frozen: no cell can change), first appearance / last presence of every type,
//!     extinction times of the three families A+G, B+P, C+O (absorbing: a family that has lost both its
//!     types cannot return);
//!   * late-window statistics (tau in [late_from tau_max, tau_max]) from a series sampled every
//!     stride = round(1/alpha) steps (~1 update per cell): mean and sd of every density, chi and act,
//!     and the autocorrelation of the family densities (first zero, dominant period, peak height);
//!   * static estimators (LZ77, ctx4, ctx12 on the 7-symbol image, normalised by uniform random
//!     7-symbol images) and isolated 2x2 blocks on log-spaced frames and on the late frames (with
//!     site-shuffled nulls on the late frames), averaged into late_est / late_blocks;
//!   * for every seed, a 64x64 crop of the final grid (base64, one byte per cell).
//! The late series (six densities, u16 per value, every 4th sample) is appended to a binary file whose
//! byte offset is stored in the record.
//!
//! Every replica with the same seed shares the initial grid and the random key (common random numbers
//! across the triangle and alpha), so neighbouring points differ only through the rule parameters.

use crate::estimators::{Static, site_shuffle};
use crate::gpu::Gpu;
use crate::philox::{effective_prob, key_of, splitmix64};
use crate::protocols::geomspace;
use crate::v5::{self, RepV5, V5, V5Gpu, V5Sim};
use serde_json::{Map, Value, json};
use std::collections::HashSet;
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub fn seed_key(seed: u64) -> [u32; 2] {
    key_of(splitmix64(0x7635_0000_0000 + seed))
}


pub fn wkey(w: &[f64; 3]) -> String {
    format!("{:.6},{:.6},{:.6}", w[0], w[1], w[2])
}

fn rkey(w: &[f64; 3], alpha: f64, seed: u64, l: usize) -> String {
    format!("{:.6},{:.6},{:.6}|{:.6}|{}|{}", w[0], w[1], w[2], alpha, seed, l)
}

fn done_keys(path: &str) -> HashSet<String> {
    let mut s = HashSet::new();
    if let Ok(txt) = std::fs::read_to_string(path) {
        for line in txt.lines() {
            if let Ok(v) = serde_json::from_str::<Value>(line) {
                if v["protocol"] == "v5sweep" {
                    let w: Vec<f64> = v["w"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
                    s.insert(rkey(&[w[0], w[1], w[2]], v["alpha"].as_f64().unwrap(), v["seed"].as_u64().unwrap(), v["L"].as_u64().unwrap() as usize));
                }
            }
        }
    }
    s
}

// ------------------------------------------------------------------ v5trace
/// Mean type densities at checkpoints over many starts (CPU engine), as analysis/v5_jscheck.mjs.
pub fn trace(l: usize, alpha: f64, w: [f64; 3], seeds: u64, tau_max: f64, nck: usize, weighted_births: bool, plain_pincer: bool, v7: bool, green_no_vote: bool) -> Value {
    let m = V5 { w, weighted_births, plain_pincer, v7, green_no_vote, ..Default::default() };
    let nsteps = (tau_max / alpha).ceil() as u32;
    let cks: Vec<u32> = (1..=nck).map(|k| ((nsteps as f64) * k as f64 / nck as f64).round() as u32).collect();
    let mut sums = vec![[0f64; 7]; nck];
    let mut sq = vec![[0f64; 7]; nck];
    let n = (l * l) as f64;
    for s in 0..seeds {
        let mut sim = V5Sim::new(&m, alpha, l, key_of(splitmix64(0xABCD_0000 + s)));
        let mut ci = 0;
        for t in 1..=nsteps {
            sim.step();
            if ci < nck && t == cks[ci] {
                let mut c = [0f64; 7];
                for &v in &sim.x {
                    c[(v & 7) as usize] += 1.0;
                }
                for q in 0..7 {
                    sums[ci][q] += c[q] / n;
                    sq[ci][q] += (c[q] / n).powi(2);
                }
                ci += 1;
            }
        }
    }
    let k = seeds as f64;
    Value::Array(
        cks.iter()
            .enumerate()
            .map(|(i, &t)| {
                let mean: Vec<f64> = sums[i].iter().map(|v| v / k).collect();
                let se: Vec<f64> = (0..7).map(|q| ((sq[i][q] / k - mean[q] * mean[q]).max(0.0) / k).sqrt()).collect();
                json!({"step": t, "mean": mean, "se": se})
            })
            .collect(),
    )
}

// ------------------------------------------------------------------ v5sweep
impl V5SweepOpts {
    /// short rule name: v5, v5.1, v5.2, v7.3, v7.4
    pub fn rules_tag(&self) -> String {
        if let Some(l) = self.lab {
            return format!("lab[{}]", l.tag());
        }
        if self.green_no_vote { "v7.4" } else if self.v7 { "v7.3" } else if self.plain_pincer { "v5.2" } else if self.weighted_births { "v5.1" } else { "v5" }
        .to_string()
    }
}

pub struct V5SweepOpts {
    pub l: usize,
    pub tau_max: f64,
    pub n_bins: usize,
    pub n_snaps: usize,
    /// > 0: each primary snapshot t gets a partner primary snapshot at t + pair_gap
    pub pair_gap: u32,
    pub late_snaps: usize,
    pub late_from: f64,
    pub est_from: f64,
    pub estimators: Vec<Static>,
    pub shuffle: bool,
    pub max_bytes: u64,
    pub series_out: Option<String>,
    /// v5.1 weighted births
    pub weighted_births: bool,
    /// v5.2 plain pincer
    pub plain_pincer: bool,
    /// v7.3 family roles (decay 0)
    pub v7: bool,
    /// v7.4: G is not a parent in births
    pub green_no_vote: bool,
    /// symmetry lab: per-family switches (parent, pincer, liquid, cannibal), decay 0
    pub lab: Option<crate::v5::Lab>,
    /// stop a replica once at most settle_frac of its cells differ between states settle_window
    /// steps apart (0 = off); its final frame then counts as the late state
    pub settle_window: u32,
    pub settle_frac: f64,
    /// stop a replica once it is a monoculture: at most one species and no products. From then on
    /// it is plain asynchronous Life of that species (no attack, product or tie can occur again).
    pub stop_mono: bool,
    /// run only these (point key "wA,wB,wC" at 6 decimals, seed) pairs (from --runs-file)
    pub only: Option<HashSet<(String, u64)>>,
    /// track the clusters of this family (0 = A+G, 1 = B+P, 2 = C+O) at every settle check (needs settle_window)
    pub track: Option<usize>,
    /// tracking interval in steps (0 = the settle window)
    pub track_every: u32,
    /// save the full final frame (one byte per cell, type 0-6) of every run whose final frame is a coexistence
    pub save_frames: Option<String>,
    /// weight quench: switch every run to these weights at tau = switch_tau + U(-switch_jitter, switch_jitter),
    /// U drawn per seed (same seed -> same switch time). Frozen/quiet stops are held until after the switch.
    pub switch_to: Option<[f64; 3]>,
    pub switch_tau: f64,
    pub switch_jitter: f64,
    /// alpha quench: at the switch step (switch_tau +- switch_jitter) every run changes its alpha to this value
    /// (hysteresis protocol; weights change too only if switch_to is also given). Steps and tau labels keep counting
    /// with the starting alpha's a_eff, so read times as steps.
    pub switch_alpha: Option<f64>,
    /// multi-stage weight schedule: (duration of the current stage in steps, jitter in steps, weights of the next
    /// stage); durations jittered per seed and stage by U(-jitter, jitter), rounded to whole steps
    pub schedule: Vec<(f64, f64, [f64; 3])>,
    /// caged stop: stop a run once, at this many consecutive settle checks, every cell that changed since the
    /// previous check sees only its own family within 2 cells, apart from frozen prey (0 = off; see
    /// caged_pockets). Then nothing that can attack or convert the moving family is in reach; recorded under "caged".
    pub stop_caged: u32,
    /// how far (cells, Chebyshev) a changed cell looks for other families in the caged test (2 = one full
    /// update of influence; 1 = direct neighbours only)
    pub caged_reach: usize,
    /// let frozen prey cells sit within reach of a moving family (off = strict: no other family at all)
    pub caged_prey: bool,
    /// save every snapshot frame (not only final coexistence frames) to save_frames
    pub save_all_frames: bool,
    /// attack-success override (pA, pB, pC); the vote keeps the weights (None = p_S = w_S / max w)
    pub attack_p: Option<[f64; 3]>,
    /// > 0: run with seed s starts from the initial grid of seed s / grid_div, while its update noise
    /// stays that of seed s (separates starting-grid and noise effects; 0 = grid and noise both from s)
    pub grid_div: u64,
    /// store the phase block map (upper case active, lower case static, by dominant type) on every classified frame
    pub frame_maps: bool,
    /// > 0: store the number of changed cells every this many steps ("act_series")
    pub act_every: u32,
    /// save the full final frame of every run (not only coexistence frames) to save_frames
    pub save_final: bool,
    /// 1..3: every live cell of the initial grid is this species (1 = A, 2 = B, 3 = C); one species alone is
    /// plain Life B3/S23 (synchronous at alpha = 1); 0 = the usual uniform mix
    pub init_species: u8,
    /// recolour this species (1/2/3) of the initial grid into the other two, picked by their weights (0 = off)
    pub init_drop: u8,
    /// with init_drop: split the dropped cells 50/50 between the other two species instead of by weight
    pub init_drop_even: bool,
    /// start with two straight walls: every live cell in the left half (x < L/2) becomes A, in the right half B
    pub init_halves: bool,
    /// > 0: start with a disc of this radius at the board centre: live cells with their centre within it become
    /// init_disc_in, all other live cells init_disc_out (overrides init_halves and init_drop)
    pub init_disc: f64,
    /// start from this board (L*L bytes, low 3 bits = type) instead of the random grid; with init_disc > 0 the
    /// disc keeps the seed's random grid (a patch of fresh soup in the given board)
    pub init_board: Option<std::sync::Arc<Vec<u8>>>,
    pub init_board_name: Option<String>,
    pub init_disc_in: u8,
    pub init_disc_out: u8,
}

/// Caged test between two states of one replica (one byte per cell, low 3 bits = type) on an l x l torus.
/// Every cell that changed must stay within one family X (old and new type), and every live cell within 2 cells
/// of it (Chebyshev, wrapping) must be of family X too, or a frozen cell (same type in both states) of X's prey:
/// B next to the A family, C or G next to the B family, A or P next to the C family. Prey cannot harm the gas;
/// eating it is a change that breaks the test until the next check. The rules act on nearest neighbours only,
/// and the caller asks for this at many consecutive checks. Returns the moving regions (8x8 blocks that changed,
/// 8-connected, wrapping) as (family 0/1/2, number of blocks), or None if the test fails or nothing moved.
pub fn caged_pockets(cur: &[u8], prev: &[u8], l: usize, reach: usize, prey_ok: bool) -> Option<Vec<(u8, usize)>> {
    const FAM: [u8; 7] = [0, 1, 2, 4, 4, 2, 1]; // bit per family: A,G -> 1; B,P -> 2; C,O -> 4
    // prey types of each family as a bit set over cell types: A+G eats B; B+P eats C and G; C+O eats A and P
    const PREY: [u8; 3] = [1 << 2, 1 << 3 | 1 << 6, 1 << 1 | 1 << 5];
    let nb = l / 8;
    let mut mv = vec![0u8; nb * nb]; // family bits of the changes in each block
    let mut any = false;
    for k in 0..l * l {
        let (a, b) = (cur[k] & 7, prev[k] & 7);
        if a == b {
            continue;
        }
        any = true;
        let fam = FAM[a as usize] | FAM[b as usize];
        if fam.count_ones() != 1 {
            return None; // a cell moved between families: an attack, conversion or reversion
        }
        let fx = fam.trailing_zeros() as usize;
        let (y, x) = (k / l, k % l);
        for dy in l - reach..=l + reach {
            let row = (y + dy) % l * l;
            for dx in l - reach..=l + reach {
                let q = row + (x + dx) % l;
                let v = cur[q] & 7;
                let f = FAM[v as usize];
                if f == 0 || f == fam {
                    continue;
                }
                if !prey_ok || PREY[fx] >> v & 1 == 0 || prev[q] & 7 != v {
                    return None;
                }
            }
        }
        mv[(y / 8) * nb + x / 8] |= fam;
    }
    if !any {
        return None;
    }
    let mut lab = vec![usize::MAX; nb * nb];
    let mut out = vec![];
    let nbr = |b: usize| {
        let (y, x) = ((b / nb) as isize, (b % nb) as isize);
        let n = nb as isize;
        (-1..=1).flat_map(move |dy| (-1..=1).map(move |dx| ((y + dy).rem_euclid(n) * n + (x + dx).rem_euclid(n)) as usize))
    };
    for s0 in 0..nb * nb {
        if mv[s0] == 0 || lab[s0] != usize::MAX {
            continue;
        }
        let id = out.len();
        let (mut stack, mut n, mut fam) = (vec![s0], 0usize, 0u8);
        lab[s0] = id;
        while let Some(b) = stack.pop() {
            n += 1;
            fam |= mv[b];
            for c in nbr(b) {
                if mv[c] != 0 && lab[c] == usize::MAX {
                    lab[c] = id;
                    stack.push(c);
                }
            }
        }
        if fam.count_ones() > 1 {
            return None; // two families' changes touch across a block boundary
        }
        out.push((fam.trailing_zeros() as u8 % 8, n));
    }
    Some(out)
}

/// 8x8 blocks with any changed cell, and the same grown by one block on every side (wrapping): the zone a
/// caged streak must stay inside.
pub fn moving_zone(cur: &[u8], prev: &[u8], l: usize) -> (Vec<bool>, Vec<bool>) {
    let nb = l / 8;
    let mut mv = vec![false; nb * nb];
    for (k, (a, b)) in cur.iter().zip(prev).enumerate() {
        if (a & 7) != (b & 7) {
            mv[(k / l / 8) * nb + (k % l) / 8] = true;
        }
    }
    let mut z = vec![false; nb * nb];
    for b in (0..nb * nb).filter(|&b| mv[b]) {
        let (y, x) = (b / nb, b % nb);
        for dy in [nb - 1, 0, 1] {
            for dx in [nb - 1, 0, 1] {
                z[(y + dy) % nb * nb + (x + dx) % nb] = true;
            }
        }
    }
    (mv, z)
}

/// Per-seed switch-time offset, uniform in [-j, j] (splitmix64 of the seed).
pub fn switch_offset(seed: u64, j: f64) -> f64 {
    let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15).wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ 0x5157_1C4E_D00D_F00D;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    let u = (z >> 11) as f64 / (1u64 << 53) as f64;
    j * (2.0 * u - 1.0)
}

/// Autocorrelation summary of a series: (first zero crossing lag, dominant period lag, its acf value).
/// Lags in samples. The dominant period is the highest local maximum of the acf after the first zero
/// crossing (None if the acf never crosses zero within the window or has no positive maximum after it).
fn acf_summary(x: &[f32]) -> (Option<usize>, Option<usize>, Option<f64>) {
    let n = x.len();
    if n < 16 {
        return (None, None, None);
    }
    let mean = x.iter().map(|&v| v as f64).sum::<f64>() / n as f64;
    let d: Vec<f64> = x.iter().map(|&v| v as f64 - mean).collect();
    let var = d.iter().map(|v| v * v).sum::<f64>();
    if var <= 0.0 {
        return (None, None, None);
    }
    let maxlag = n / 2;
    let acf: Vec<f64> = (0..maxlag).map(|k| d[..n - k].iter().zip(&d[k..]).map(|(a, b)| a * b).sum::<f64>() / var).collect();
    let z = acf.iter().position(|&v| v <= 0.0);
    let Some(z) = z else { return (None, None, None) };
    let mut best: Option<(usize, f64)> = None;
    for k in z + 1..maxlag.saturating_sub(1) {
        if acf[k] > 0.0 && acf[k] >= acf[k - 1] && acf[k] > acf[k + 1] && best.map_or(true, |b| acf[k] > b.1) {
            best = Some((k, acf[k]));
        }
    }
    (Some(z), best.map(|b| b.0), best.map(|b| b.1))
}

struct Acc {
    sums: Vec<Vec<f64>>, // [channel][bin]
    cnt: Vec<u64>,
    absorbed: Option<u32>,
    first_seen: [Option<u32>; 7],
    last_seen: [Option<u32>; 7],
    fam_ext: [Option<u32>; 3],
    late: Vec<[f32; 8]>, // A, B, C, O, P, G, chi, act per sample
    frames: Vec<Value>,
    final_counts: [u64; 7],
    crop: Option<String>,
    tracker: Option<crate::clusters::Tracker>,
    phase: Option<Value>,
    frame_file: Option<String>,
    act_ser: Vec<u32>,
    settle_d: Vec<[u32; 2]>,
}

const CHANNELS: [&str; 8] = ["chi", "act", "rho_A", "rho_B", "rho_C", "rho_O", "rho_P", "rho_G"];

fn b64(x: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut s = String::with_capacity(x.len() * 4 / 3 + 4);
    for ch in x.chunks(3) {
        let v = (ch[0] as u32) << 16 | (*ch.get(1).unwrap_or(&0) as u32) << 8 | *ch.get(2).unwrap_or(&0) as u32;
        for k in 0..4 {
            if k <= ch.len() {
                s.push(T[(v >> (18 - 6 * k) & 63) as usize] as char);
            } else {
                s.push('=');
            }
        }
    }
    s
}

pub fn run_sweep(points: &[[f64; 3]], alphas: &[f64], seeds: &[u64], gpu: &Gpu, o: &V5SweepOpts, out: &str) {
    let l = o.l;
    let n = (l * l) as f64;
    let done = done_keys(out);
    let edges = geomspace(1.0, o.tau_max, o.n_bins + 1);
    let max_r = V5Gpu::max_reps(gpu, l, o.max_bytes);
    // warm the estimator normalisation (7 symbols) once
    for e in &o.estimators {
        crate::estimators::reference(*e, l, 7);
    }
    for &alpha in alphas {
        let mut reps: Vec<([f64; 3], u64)> = vec![];
        for p in points {
            for &s in seeds {
                if o.only.as_ref().is_some_and(|set| !set.contains(&(wkey(p), s))) {
                    continue;
                }
                if !done.contains(&rkey(p, alpha, s, l)) {
                    reps.push((*p, s));
                }
            }
        }
        if reps.is_empty() {
            continue;
        }
        let a_eff = effective_prob(alpha);
        let n_steps = (o.tau_max / a_eff).ceil() as u32;
        let stride = ((1.0 / a_eff).round() as u32).max(1);
        let late_t0 = (o.late_from * o.tau_max / a_eff).round() as u32;
        // snapshot steps: log-spaced primary frames (estimators from est_from * tau_max... and all late frames)
        let mut prim: Vec<u32> = if o.n_snaps == 0 { vec![] } else { geomspace(1.0, o.tau_max, o.n_snaps).iter().map(|&tau| ((tau / a_eff).round() as u32).clamp(1, n_steps)).collect() };
        prim.dedup();
        if o.pair_gap > 0 {
            let extra: Vec<u32> = prim.iter().map(|&t| (t + o.pair_gap).min(n_steps)).collect();
            prim.extend(extra);
            prim.sort();
            prim.dedup();
        }
        let mut late: Vec<u32> = (0..o.late_snaps)
            .map(|k| {
                let f = if o.late_snaps == 1 { 1.0 } else { k as f64 / (o.late_snaps - 1) as f64 };
                ((o.tau_max * (o.est_from + (1.0 - o.est_from) * f) / a_eff).round() as u32).clamp(1, n_steps)
            })
            .collect();
        late.dedup();
        let mut snaps: Vec<u32> = prim.iter().chain(late.iter()).copied().collect();
        snaps.push(n_steps);
        snaps.sort();
        snaps.dedup();
        let late_set: HashSet<u32> = late.iter().copied().collect();
        let prim_set: HashSet<u32> = prim.iter().copied().collect();

        for chunk in reps.chunks(max_r) {
            let t0 = Instant::now();
            let r = chunk.len();
            let mut models: Vec<V5> = chunk.iter().map(|(w, _)| V5 { w: *w, weighted_births: o.weighted_births, plain_pincer: o.plain_pincer, v7: o.v7, green_no_vote: o.green_no_vote, lab: o.lab, attack_p: o.attack_p, ..Default::default() }).collect();
            let keys: Vec<[u32; 2]> = chunk.iter().map(|(_, s)| seed_key(*s)).collect();
            // initial grids depend only on the seed
            let mut init_cache: std::collections::HashMap<u64, Vec<u8>> = std::collections::HashMap::new();
            let mut cells = Vec::with_capacity(r * l * l);
            for (k, (_, s)) in chunk.iter().enumerate() {
                let gs = if o.grid_div > 0 { *s / o.grid_div } else { *s };
                let isp = o.init_species;
                let g = init_cache.entry(gs).or_insert_with(|| {
                    let x = v5::init_grid(l, models[k].density, seed_key(gs));
                    if isp > 0 { x.into_iter().map(|v| if v != 0 { isp } else { 0 }).collect() } else { x }
                });
                if let Some(b) = &o.init_board {
                    let (c, r2) = (l as f64 / 2.0, o.init_disc * o.init_disc);
                    let x: Vec<u8> = b.iter().zip(g.iter()).enumerate().map(|(i, (&bv, &gv))| {
                        let (dx, dy) = ((i % l) as f64 + 0.5 - c, (i / l) as f64 + 0.5 - c);
                        if dx * dx + dy * dy < r2 { gv } else { bv & 7 }
                    }).collect();
                    cells.extend_from_slice(&x);
                } else if o.init_disc > 0.0 {
                    // one disc of init_disc_in at the centre, init_disc_out everywhere else
                    let (c, r2) = (l as f64 / 2.0, o.init_disc * o.init_disc);
                    let x: Vec<u8> = g.iter().enumerate().map(|(i, &v)| {
                        if v == 0 { return 0; }
                        let (dx, dy) = ((i % l) as f64 + 0.5 - c, (i / l) as f64 + 0.5 - c);
                        if dx * dx + dy * dy < r2 { o.init_disc_in } else { o.init_disc_out }
                    }).collect();
                    cells.extend_from_slice(&x);
                } else if o.init_halves {
                    // two straight vertical walls on the torus (at x = 0 and x = L/2): live cells left half A, right half B
                    let x: Vec<u8> = g.iter().enumerate().map(|(i, &v)| if v == 0 { 0 } else if i % l < l / 2 { 1 } else { 2 }).collect();
                    cells.extend_from_slice(&x);
                } else if o.init_drop > 0 {
                    // recolour the dropped species into the other two in proportion to this run's weights
                    let d = o.init_drop as usize;
                    let w = chunk[k].0;
                    let oth: Vec<usize> = (1..=3).filter(|&x| x != d).collect();
                    let (wa, wb) = (w[oth[0] - 1], w[oth[1] - 1]);
                    let pa = if o.init_drop_even { 0.5 } else if wa + wb > 0.0 { wa / (wa + wb) } else { 0.5 };
                    let key = seed_key(gs);
                    let x: Vec<u8> = g.iter().enumerate().map(|(i, &v)| {
                        if v as usize != d { return v; }
                        let u = v5::draws(key, i as u32, 0x0D20_B5EE)[0] as f64 / 4294967296.0;
                        if u < pa { oth[0] as u8 } else { oth[1] as u8 }
                    }).collect();
                    cells.extend_from_slice(&x);
                } else {
                    cells.extend_from_slice(g);
                }
            }
            drop(init_cache);
            let rg: Vec<RepV5> = (0..r).map(|k| RepV5::new(&models[k].thresholds(alpha), keys[k])).collect();
            // weight quench: per-run switch step (None = no switch)
            let sw: Vec<Option<u32>> = chunk
                .iter()
                .map(|(_, s)| (o.switch_to.is_some() || o.switch_alpha.is_some()).then(|| (((o.switch_tau + switch_offset(*s, o.switch_jitter)) / a_eff).round() as u32).clamp(1, n_steps)))
                .collect();
            let models_after: Vec<V5> = models.iter().map(|m| V5 { w: o.switch_to.unwrap_or(m.w), ..*m }).collect();
            // current alpha of every replica (changes at the switch when switch_alpha is set)
            let mut alpha_cur: Vec<f64> = vec![alpha; r];
            // multi-stage schedule: per run, the (step, weights) of every later stage
            let sched: Vec<Vec<(u32, [f64; 3])>> = chunk
                .iter()
                .map(|(_, s)| {
                    let mut at = 0u32;
                    o.schedule
                        .iter()
                        .enumerate()
                        .map(|(k, (dur, jit, w))| {
                            let off = switch_offset(s ^ ((k as u64 + 1) << 48), *jit);
                            at = (at + (dur + off).round().max(1.0) as u32).min(n_steps);
                            (at, *w)
                        })
                        .collect()
                })
                .collect();
            // last weight change of each run: frozen/quiet stops are held until after it
            let last_sw: Vec<Option<u32>> = (0..r).map(|i| sched[i].last().map(|x| x.0).or(sw[i])).collect();
            let mut g = V5Gpu::new(gpu, l, rg, &cells);
            drop(cells);
            let accs: Vec<Mutex<Acc>> = (0..r)
                .map(|_| {
                    Mutex::new(Acc {
                        sums: vec![vec![0.0; o.n_bins]; CHANNELS.len()],
                        cnt: vec![0; o.n_bins],
                        absorbed: None,
                        first_seen: [None; 7],
                        last_seen: [None; 7],
                        fam_ext: [None; 3],
                        late: vec![],
                        frames: vec![],
                        final_counts: [0; 7],
                        crop: None,
                        tracker: o.track.map(|_| crate::clusters::Tracker::default()),
                        phase: None,
                        frame_file: None,
                        act_ser: vec![],
                        settle_d: vec![],
                    })
                })
                .collect();
            let mut absorbed: Vec<Option<u32>> = vec![None; r];
            let mut settled: Vec<Option<u32>> = vec![None; r];
            let mut cage_streak: Vec<(u32, u32)> = vec![(0, 0); r]; // (consecutive caged checks, first step)
            let mut cage_zone: Vec<Vec<bool>> = vec![vec![]; r]; // moving blocks (+1 block) when the streak began
            let mut caged: Vec<Option<(u32, Vec<(u8, usize)>)>> = vec![None; r];
            let mut mono: Vec<Option<u32>> = vec![None; r];
            let mut prev_state: Option<Vec<u8>> = None;
            let w_set = o.settle_window;
            let t_every = if o.track_every > 0 { o.track_every } else { w_set.max(1) };
            rayon::scope(|sc| {
                let accs = &accs;
                let mut t = 0u32;
                let mut si = 0usize;
                while t < n_steps {
                    let next_snap = snaps[si];
                    let mut k = (next_snap - t).min(v5::MAX_BLOCK);
                    if w_set > 0 {
                        k = k.min(w_set - t % w_set);
                    }
                    if o.track.is_some() {
                        k = k.min(t_every - t % t_every);
                    }
                    for s in sw.iter().flatten().chain(sched.iter().flatten().map(|x| &x.0)) {
                        if *s > t {
                            k = k.min(*s - t);
                        }
                    }
                    let cs = g.step_block(k);
                    for (j, row) in cs.iter().enumerate() {
                        let tt = t + j as u32;
                        let tau = a_eff * tt as f64;
                        for i in 0..r {
                            if absorbed[i].is_some() || settled[i].is_some() || mono[i].is_some() {
                                continue;
                            }
                            let c = &row[i];
                            if o.stop_mono && c[4] + c[5] + c[6] == 0 && (1..4).filter(|&q| c[q] > 0).count() <= 1 {
                                mono[i] = Some(tt);
                            }
                            let mut a = accs[i].lock().unwrap();
                            if c[0] == 0 && last_sw[i].map_or(true, |s| tt >= s) {
                                absorbed[i] = Some(tt);
                                a.absorbed = Some(tt);
                            }
                            for q in 1..7 {
                                if c[q] > 0 {
                                    if a.first_seen[q].is_none() {
                                        a.first_seen[q] = Some(tt);
                                    }
                                    a.last_seen[q] = Some(tt);
                                }
                            }
                            for f in 0..3 {
                                // families: A+G, B+P, C+O
                                let fam = c[1 + f] + c[[6, 5, 4][f]];
                                if fam == 0 && a.fam_ext[f].is_none() {
                                    a.fam_ext[f] = Some(tt);
                                }
                            }
                            let v = [c[0] as f64 / n, c[7] as f64 / n, c[1] as f64 / n, c[2] as f64 / n, c[3] as f64 / n, c[4] as f64 / n, c[5] as f64 / n, c[6] as f64 / n];
                            if tau >= 1.0 && tau <= o.tau_max {
                                let b = edges.partition_point(|&e| e <= tau).saturating_sub(1).min(o.n_bins - 1);
                                for q in 0..8 {
                                    a.sums[q][b] += v[q];
                                }
                                a.cnt[b] += 1;
                            }
                            if o.act_every > 0 && tt % o.act_every == 0 {
                                a.act_ser.push(c[7] as u32);
                            }
                            if tt >= late_t0 && (tt - late_t0) % stride == 0 {
                                a.late.push([v[2] as f32, v[3] as f32, v[4] as f32, v[5] as f32, v[6] as f32, v[7] as f32, v[0] as f32, v[1] as f32]);
                            }
                        }
                    }
                    for i in 0..r {
                        if absorbed[i].is_some() || mono[i].is_some() {
                            g.set_done(i);
                        }
                    }
                    t += k;
                    for i in 0..r {
                        if sw[i] == Some(t) {
                            models[i] = models_after[i];
                            if let Some(a2) = o.switch_alpha {
                                alpha_cur[i] = a2;
                            }
                            g.set_rep(i, RepV5::new(&models[i].thresholds(alpha_cur[i]), keys[i]));
                        }
                        if let Some((_, w)) = sched[i].iter().find(|x| x.0 == t) {
                            models[i].w = *w;
                            g.set_rep(i, RepV5::new(&models[i].thresholds(alpha_cur[i]), keys[i]));
                        }
                    }
                    let mut all_done = false;
                    let mut snap_now: Option<Vec<u8>> = None;
                    let do_settle = w_set > 0 && t % w_set == 0 && t < n_steps;
                    let do_track = o.track.is_some() && t % t_every == 0 && t < n_steps;
                    if do_settle || do_track {
                        let cur = g.read_all();
                        let cells = l * l;
                        if let Some(f) = o.track.filter(|_| do_track) {
                            // cluster tracking for the replicas still running before this check
                            let mut mask = [false; 8];
                            mask[1 + f] = true;
                            mask[[6, 5, 4][f]] = true;
                            use rayon::prelude::*;
                            (0..r).into_par_iter().filter(|&i| absorbed[i].is_none() && settled[i].is_none() && mono[i].is_none()).for_each(|i| {
                                let mut a = accs[i].lock().unwrap();
                                a.tracker.as_mut().unwrap().update(&cur[i * cells..(i + 1) * cells], l, mask, t);
                            });
                        }
                        if !do_settle {
                            // tracking check only
                        } else {
                        if let Some(p) = &prev_state {
                            for i in 0..r {
                                if absorbed[i].is_some() || settled[i].is_some() || mono[i].is_some() || last_sw[i].is_some_and(|s| t < s + w_set) {
                                    continue;
                                }
                                let (ci, pi) = (&cur[i * cells..(i + 1) * cells], &p[i * cells..(i + 1) * cells]);
                                let d = ci.iter().zip(pi).filter(|(a, b)| (**a & 7) != (**b & 7)).count();
                                accs[i].lock().unwrap().settle_d.push([t, d as u32]);
                                if (d as f64) <= o.settle_frac * cells as f64 {
                                    settled[i] = Some(t);
                                    g.set_done(i);
                                } else if o.stop_caged > 0 {
                                    match caged_pockets(ci, pi, l, o.caged_reach, o.caged_prey) {
                                        Some(pk) => {
                                            // the moving cells must stay inside the zone where the streak began;
                                            // a pocket still spreading restarts the streak from here
                                            let (mvb, z) = moving_zone(ci, pi, l);
                                            let st = &mut cage_streak[i];
                                            let inside = st.0 > 0 && mvb.iter().zip(&cage_zone[i]).all(|(m, zz)| !*m || *zz);
                                            if !inside {
                                                *st = (0, t);
                                                cage_zone[i] = z;
                                            }
                                            st.0 += 1;
                                            if st.0 >= o.stop_caged {
                                                caged[i] = Some((st.1, pk));
                                                settled[i] = Some(t);
                                                g.set_done(i);
                                            }
                                        }
                                        None => cage_streak[i].0 = 0,
                                    }
                                }
                            }
                        }
                        all_done = (0..r).all(|i| absorbed[i].is_some() || settled[i].is_some() || mono[i].is_some());
                        if all_done {
                            snap_now = Some(cur);
                        } else {
                            prev_state = Some(cur);
                        }
                        }
                    }
                    if t == next_snap || all_done {
                        if t == next_snap {
                            si += 1;
                        }
                        let all = std::sync::Arc::new(match snap_now.take() {
                            Some(v) => v,
                            None => g.read_all(),
                        });
                        let is_final = t == n_steps || all_done;
                        let is_late = late_set.contains(&t) || (w_set > 0 && is_final);
                        let is_prim = prim_set.contains(&t);
                        for i in 0..r {
                            let all = all.clone();
                            let est = o.estimators.clone();
                            let shuffle = o.shuffle && is_late;
                            let th_i = models[i].thresholds(alpha_cur[i]);
                            let (w_i, s_i) = chunk[i];
                            let sdir = o.save_frames.clone();
                            let tag = o.rules_tag();
                            let save_all = o.save_all_frames;
                            let save_final = o.save_final;
                            let fmaps = o.frame_maps;
                            sc.spawn(move |_| {
                                // spatial phases of the final frame (raw bytes: the FRESH bit matters for v5/v5.1)
                                let ph = if is_final || is_late || is_prim { Some(crate::phases::classify(&all[i * l * l..(i + 1) * l * l], l, &th_i)) } else { None };
                                let x: Vec<u8> = all[i * l * l..(i + 1) * l * l].iter().map(|v| v & 7).collect();
                                drop(all);
                                let mut ffile = None;
                                let keep = (is_final && ph.as_ref().is_some_and(|p| p.1)) || (save_all && (is_prim || is_late || is_final)) || (save_final && is_final);
                                if let (true, Some(d)) = (keep, &sdir) {
                                    let f = format!("{d}/{tag}_a{alpha:.3}_w{:.4}_{:.4}_{:.4}_s{s_i}_t{t}_L{l}.bin", w_i[0], w_i[1], w_i[2]);
                                    std::fs::write(&f, &x).expect("frame file");
                                    ffile = Some(f);
                                }
                                let mut pops = [0u64; 7];
                                for &v in &x {
                                    pops[v as usize] += 1;
                                }
                                let mut fr = json!({"t": t, "tau": a_eff * t as f64, "late": is_late, "rho": pops[1..].iter().map(|&p| p as f64 / n).collect::<Vec<_>>()});
                                if let Some((p, _)) = &ph {
                                    fr["rho_b"] = p["active_frac"].clone();
                                    fr["flicker"] = p["flicker_frac"].clone();
                                    fr["chi"] = p["unstable_frac"].clone();
                                    if fmaps {
                                        fr["map"] = p["map"].clone();
                                        fr["label"] = p["label"].clone();
                                    }
                                }
                                if is_late || is_prim {
                                    let mut kk = Map::new();
                                    let mut ks = Map::new();
                                    let occupied = pops[1..].iter().sum::<u64>();
                                    let sh = if shuffle && occupied > 0 && (occupied as usize) < x.len() { Some(site_shuffle(&x, 0xC0FFEE ^ (i as u64) << 40 ^ t as u64)) } else { None };
                                    for e in &est {
                                        kk.insert(e.name().into(), json!(e.normalised_m(&x, l, 7)));
                                        if let Some(s) = &sh {
                                            ks.insert(e.name().into(), json!(e.normalised_m(s, l, 7)));
                                        }
                                    }
                                    fr["K"] = Value::Object(kk);
                                    if !ks.is_empty() {
                                        fr["K_shuf"] = Value::Object(ks);
                                    }
                                    fr["blocks"] = json!(v5::isolated_blocks(&x, l));
                                }
                                let mut a = accs[i].lock().unwrap();
                                if is_final {
                                    a.final_counts = pops;
                                    a.phase = ph.map(|p| p.0);
                                    a.frame_file = ffile;
                                    let crop: Vec<u8> = (0..64.min(l)).flat_map(|y| x[y * l..y * l + 64.min(l)].to_vec()).collect();
                                    a.crop = Some(b64(&crop));
                                }
                                if is_late || is_prim {
                                    a.frames.push(fr);
                                }
                            });
                        }
                    }
                    if all_done {
                        break;
                    }
                }
            });
            let secs = t0.elapsed().as_secs_f64();
            let mut series_file = o.series_out.as_ref().map(|p| std::fs::OpenOptions::new().create(true).append(true).open(p).expect("series file"));
            use rayon::prelude::*;
            let built: Vec<(Map<String, Value>, Option<(Vec<u8>, usize, f64)>)> = (0..r).into_par_iter().map(|i| {
                let (w, s) = &chunk[i];
                let mut a = accs[i].lock().unwrap();
                let mut sbytes: Option<(Vec<u8>, usize, f64)> = None;
                let abs_tau = a.absorbed.map(|t| a_eff * t as f64);
                let mut m = Map::new();
                m.insert("protocol".into(), json!("v5sweep"));
                if let Some(p) = o.attack_p {
                    m.insert("attack_p".into(), json!(p));
                }
                m.insert("rules".into(), json!(format!("TriLife-{} (decay 0)", o.rules_tag()).replace("v5 (decay 0)", "v5").replace("v5.1 (decay 0)", "v5.1").replace("v5.2 (decay 0)", "v5.2")));
                m.insert("w".into(), json!(w));
                if let Some(st) = sw[i] {
                    m.insert("switch".into(), json!({"w_after": o.switch_to, "alpha_after": o.switch_alpha, "step": st, "tau": a_eff * st as f64, "tau_nominal": o.switch_tau, "jitter": o.switch_jitter}));
                }
                if !sched[i].is_empty() {
                    m.insert("schedule".into(), json!({
                        "plan": o.schedule.iter().map(|(d, j, w)| json!({"steps": d, "jitter": j, "then_w": w})).collect::<Vec<_>>(),
                        "switches": sched[i].iter().map(|(st, w)| json!({"step": st, "tau": a_eff * *st as f64, "w": w})).collect::<Vec<_>>()}));
                }
                m.insert("alpha".into(), json!(alpha));
                m.insert("alpha_eff".into(), json!(a_eff));
                m.insert("seed".into(), json!(s));
                if o.init_drop > 0 {
                    m.insert("init_drop".into(), json!(["", "A", "B", "C"][o.init_drop as usize]));
                    m.insert("init_drop_even".into(), json!(o.init_drop_even));
                }
                if o.init_halves {
                    m.insert("init_halves".into(), json!(true));
                }
                if let Some(b) = &o.init_board_name {
                    m.insert("init_board".into(), json!(b));
                }
                if o.init_disc > 0.0 {
                    let nm = ["", "A", "B", "C"];
                    let (di, dout) = (nm[o.init_disc_in as usize], nm[o.init_disc_out as usize]);
                    m.insert("init_disc".into(), json!({"radius": o.init_disc, "in": di, "out": dout}));
                }
                if o.init_species > 0 {
                    m.insert("init_species".into(), json!(["", "A", "B", "C"][o.init_species as usize]));
                }
                if o.grid_div > 0 {
                    m.insert("grid_seed".into(), json!(s / o.grid_div));
                }
                m.insert("L".into(), json!(l));
                m.insert("prod".into(), json!({"lo": models[i].lo, "hi": models[i].hi, "kill": models[i].kill, "birth": false}));
                m.insert("density0".into(), json!(models[i].density));
                m.insert("tau_max".into(), json!(o.tau_max));
                m.insert("n_steps".into(), json!(n_steps));
                m.insert("absorbed_step".into(), json!(a.absorbed));
                m.insert("absorbed_tau".into(), json!(abs_tau));
                m.insert("settled_step".into(), json!(settled[i]));
                if let Some((from, pk)) = &caged[i] {
                    // a caged stop also sets settled_step; the pockets are the moving regions at the last check
                    m.insert("caged".into(), json!({"step": settled[i], "tau": settled[i].map(|t| a_eff * t as f64), "since_step": from, "checks": o.stop_caged, "reach": o.caged_reach, "prey_ok": o.caged_prey,
                        "pockets": pk.iter().map(|(f, nbk)| { let fam = ["A+G", "B+P", "C+O"][*f as usize]; json!({"family": fam, "blocks": nbk}) }).collect::<Vec<_>>()}));
                }
                m.insert("settled_tau".into(), json!(settled[i].map(|t| a_eff * t as f64)));
                m.insert("mono_step".into(), json!(mono[i]));
                m.insert("mono_tau".into(), json!(mono[i].map(|t| a_eff * t as f64)));
                if o.act_every > 0 {
                    m.insert("act_series".into(), json!({"every": o.act_every, "changed": a.act_ser}));
                }
                if o.settle_window > 0 && !a.settle_d.is_empty() {
                    m.insert("settle_d".into(), json!(a.settle_d));
                }
                if o.settle_window > 0 {
                    m.insert("settle".into(), json!({"window": o.settle_window, "frac": o.settle_frac}));
                }
                m.insert("tau_edges".into(), json!(edges));
                // last per-step counts before absorption (frozen bins repeat them)
                let fc = a.final_counts;
                for (q, name) in CHANNELS.iter().enumerate() {
                    let v: Vec<Value> = (0..o.n_bins)
                        .map(|b| {
                            if a.cnt[b] > 0 {
                                json!(a.sums[q][b] / a.cnt[b] as f64)
                            } else if abs_tau.map_or(false, |ta| ta <= edges[b + 1]) {
                                json!(if q < 2 { 0.0 } else { fc[q - 1] as f64 / n })
                            } else {
                                Value::Null
                            }
                        })
                        .collect();
                    m.insert((*name).into(), Value::Array(v));
                }
                let tau_of = |x: Option<u32>| x.map(|t| a_eff * t as f64);
                m.insert("first_seen_tau".into(), json!((1..7).map(|q| tau_of(a.first_seen[q])).collect::<Vec<_>>()));
                // last presence: None if present at the end
                m.insert("last_seen_tau".into(), json!((1..7).map(|q| if fc[q] > 0 { None } else { tau_of(a.last_seen[q]) }).collect::<Vec<_>>()));
                m.insert("family_ext_tau".into(), json!((0..3).map(|f| tau_of(a.fam_ext[f])).collect::<Vec<_>>()));
                if let Some(f) = o.track {
                    let ext = a.fam_ext[f];
                    let tk = a.tracker.as_mut().unwrap();
                    tk.finish(ext);
                    // lineages (a cluster with everything that split from or merged with it) that reached 30 cells;
                    // smaller ones only counted
                    let n_tracks = tk.tracks.len();
                    let lins = tk.lineages();
                    let rows: Vec<[Option<u32>; 6]> = lins.iter().filter(|g| g.max_size >= 30).map(|g| [Some(g.born), Some(g.born_kind), g.end, Some(g.size0), Some(g.max_size), Some(g.n_tracks)]).collect();
                    let small = lins.len() - rows.len();
                    let fam_name = ["A+G", "B+P", "C+O"][f];
                    m.insert("tracks".into(), json!({"family": fam_name, "interval": if o.track_every > 0 { o.track_every } else { o.settle_window }, "checks": tk.checks, "n_tracks": n_tracks,
                        "cols": ["born_step", "born_kind (0 initial, 1 nucleated)", "end_step (last step alive; null = alive at the stop)", "size_at_birth", "max_size", "n_tracks"],
                        "rows": rows, "n_small": small,
                        "series_cols": ["step", "clusters", "clusters_ge4", "cells", "largest"], "series": tk.series}));
                }
                m.insert("final_rho".into(), json!((1..7).map(|q| fc[q] as f64 / n).collect::<Vec<_>>()));
                m.insert("types".into(), json!(["A", "B", "C", "O", "P", "G"]));
                // late series: frozen replicas repeat their frozen counts to the end
                let mut lat = std::mem::take(&mut a.late);
                if let Some(ta) = a.absorbed {
                    let n_late_total = if n_steps > late_t0 { ((n_steps - 1 - late_t0) / stride + 1) as usize } else { 0 };
                    let _ = ta;
                    let fz = [fc[1] as f32 / n as f32, fc[2] as f32 / n as f32, fc[3] as f32 / n as f32, fc[4] as f32 / n as f32, fc[5] as f32 / n as f32, fc[6] as f32 / n as f32, 0.0, 0.0];
                    while lat.len() < n_late_total {
                        lat.push(fz);
                    }
                }
                let ls = lat.len();
                if ls > 0 {
                    let mut st = Map::new();
                    let names = ["rho_A", "rho_B", "rho_C", "rho_O", "rho_P", "rho_G", "chi", "act"];
                    for q in 0..8 {
                        let mean = lat.iter().map(|v| v[q] as f64).sum::<f64>() / ls as f64;
                        let sd = (lat.iter().map(|v| (v[q] as f64 - mean).powi(2)).sum::<f64>() / ls as f64).sqrt();
                        st.insert(names[q].into(), json!({"mean": mean, "sd": sd}));
                    }
                    let mut acf = Map::new();
                    let fams = [("fam_A", [0usize, 5]), ("fam_B", [1, 4]), ("fam_C", [2, 3])];
                    for (nm, ix) in fams {
                        let x: Vec<f32> = lat.iter().map(|v| v[ix[0]] + v[ix[1]]).collect();
                        let (z, p, h) = acf_summary(&x);
                        let dt = a_eff * stride as f64;
                        acf.insert(nm.into(), json!({"zero_tau": z.map(|v| v as f64 * dt), "period_tau": p.map(|v| v as f64 * dt), "peak": h}));
                    }
                    let tot: Vec<f32> = lat.iter().map(|v| v[..6].iter().sum()).collect();
                    let (z, p, h) = acf_summary(&tot);
                    let dt = a_eff * stride as f64;
                    acf.insert("live".into(), json!({"zero_tau": z.map(|v| v as f64 * dt), "period_tau": p.map(|v| v as f64 * dt), "peak": h}));
                    m.insert("late_stats".into(), Value::Object(st));
                    m.insert("late_acf".into(), Value::Object(acf));
                    m.insert("late_dt".into(), json!(dt));
                    m.insert("late_n".into(), json!(ls));
                    if o.series_out.is_some() {
                        let mut buf: Vec<u8> = vec![];
                        let mut ns = 0;
                        for v in lat.iter().step_by(4) {
                            for q in 0..6 {
                                buf.extend_from_slice(&((v[q].clamp(0.0, 1.0) * 65535.0).round() as u16).to_le_bytes());
                            }
                            ns += 1;
                        }
                        sbytes = Some((buf, ns, dt * 4.0));
                    }
                }
                // frames and late averages
                a.frames.sort_by_key(|f| f["t"].as_u64().unwrap_or(0));
                let lf: Vec<&Value> = a.frames.iter().filter(|f| f["late"] == true).collect();
                if !lf.is_empty() {
                    let mut le = Map::new();
                    for e in &o.estimators {
                        for (key, nm) in [("K", e.name().to_string()), ("K_shuf", format!("{}_shuf", e.name()))] {
                            let vals: Vec<f64> = lf.iter().filter_map(|f| f[key][e.name()].as_f64()).collect();
                            if !vals.is_empty() {
                                let mean = vals.iter().sum::<f64>() / vals.len() as f64;
                                let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / vals.len() as f64).sqrt();
                                le.insert(nm, json!({"mean": mean, "sd": sd, "n": vals.len()}));
                            }
                        }
                    }
                    m.insert("late_est".into(), Value::Object(le));
                    let mut bs = [0f64; 6];
                    for f in &lf {
                        for q in 0..6 {
                            bs[q] += f["blocks"][q].as_f64().unwrap_or(0.0);
                        }
                    }
                    let per = 1000.0 / n / lf.len() as f64;
                    m.insert(
                        "late_blocks".into(),
                        json!({"per_1000": bs.iter().map(|v| v * per).collect::<Vec<_>>(), "labels": ["total", "pure A", "pure B", "pure C", "mixed ABC", "with product"], "frames": lf.len()}),
                    );
                }
                m.insert("frames".into(), Value::Array(std::mem::take(&mut a.frames)));
                if let Some(p) = a.phase.take() {
                    m.insert("phase".into(), p);
                }
                if let Some(f) = a.frame_file.take() {
                    m.insert("frame_file".into(), json!(f));
                }
                if let Some(c) = a.crop.take() {
                    m.insert("crop64".into(), json!(c));
                }
                m.insert("batch_seconds".into(), json!(secs));
                m.insert("batch_size".into(), json!(r));
                (m, sbytes)
            }).collect();
            let mut lines = String::new();
            for (mut m, sb) in built {
                if let (Some(f), Some((buf, ns, dt))) = (series_file.as_mut(), sb) {
                    let off = f.metadata().map(|md| md.len()).unwrap_or(0);
                    f.write_all(&buf).unwrap();
                    m.insert("series".into(), json!({"offset": off, "n": ns, "dt": dt, "types": 6, "fmt": "u16le/65535"}));
                }
                lines.push_str(&Value::Object(m).to_string());
                lines.push('\n');
            }
            std::fs::OpenOptions::new().create(true).append(true).open(out).expect("open output").write_all(lines.as_bytes()).unwrap();
            let frozen = absorbed.iter().filter(|a| a.is_some()).count();
            eprintln!("[v5sweep] alpha {alpha}: batch of {r} ({} steps) in {secs:.1}s, {frozen} frozen", n_steps);
        }
    }
}

#[cfg(test)]
mod caged_tests {
    use super::caged_pockets;
    fn grid(l: usize, f: impl Fn(usize, usize) -> u8) -> Vec<u8> {
        (0..l * l).map(|k| f(k / l, k % l)).collect()
    }
    #[test]
    fn caged_cases() {
        let l = 64;
        // A gas moving in block (2,2) = rows 16..24 x cols 16..24, G wall all around (cells > 2 away), C crystal far away
        let wall = |y: usize, x: usize| if (12..36).contains(&y) && (12..36).contains(&x) { 6 } else if y > 50 { 3 } else { 0 };
        let a = grid(l, |y, x| if (16..24).contains(&y) && (16..24).contains(&x) { if (x + y) % 2 == 0 { 1 } else { 0 } } else { wall(y, x) });
        let b = grid(l, |y, x| if (16..24).contains(&y) && (16..24).contains(&x) { if (x + y) % 2 == 1 { 1 } else { 0 } } else { wall(y, x) });
        let pk = caged_pockets(&a, &b, l, 2, true).expect("A gas in G cage is caged");
        assert_eq!(pk, vec![(0, 1)]);
        // an O cell 2 cells from the moving gas: two families within reach -> not caged
        let (mut a2, mut b2) = (a.clone(), b.clone());
        a2[25 * l + 20] = 4;
        b2[25 * l + 20] = 4;
        assert!(caged_pockets(&a2, &b2, l, 2, true).is_none());
        // a frozen B (A's prey) 2 cells away is harmless -> caged; the same B moving is not
        let (mut a4, mut b4) = (a.clone(), b.clone());
        a4[25 * l + 20] = 2;
        b4[25 * l + 20] = 2;
        assert!(caged_pockets(&a4, &b4, l, 2, true).is_some());
        b4[25 * l + 20] = 0;
        assert!(caged_pockets(&a4, &b4, l, 2, true).is_none());
        // the same O 3 cells away is out of reach -> still caged
        let (mut a3, mut b3) = (a.clone(), b.clone());
        a3[26 * l + 20] = 4;
        b3[26 * l + 20] = 4;
        assert!(caged_pockets(&a3, &b3, l, 2, true).is_some());
        // nothing moved -> None (left to the quiet/frozen stops)
        assert!(caged_pockets(&a, &a, l, 2, true).is_none());
        // two pockets of different families, each pure: caged
        let c1 = grid(l, |y, x| if y < 8 && x < 8 { ((x + y) % 2) as u8 } else if (40..48).contains(&y) && (40..48).contains(&x) { 3 * ((x + y) % 2) as u8 } else { 0 });
        let c2 = grid(l, |y, x| if y < 8 && x < 8 { ((x + y + 1) % 2) as u8 } else if (40..48).contains(&y) && (40..48).contains(&x) { 3 * ((x + y + 1) % 2) as u8 } else { 0 });
        let mut pk2 = caged_pockets(&c1, &c2, l, 2, true).expect("separate pure pockets");
        pk2.sort();
        assert_eq!(pk2, vec![(0, 1), (2, 1)]);
        // pocket wrapping across the torus edge counts as one region
        let w1 = grid(l, |y, x| if y < 8 && (x < 8 || x >= 56) { ((x + y) % 2) as u8 } else { 0 });
        let w2 = grid(l, |y, x| if y < 8 && (x < 8 || x >= 56) { ((x + y + 1) % 2) as u8 } else { 0 });
        assert_eq!(caged_pockets(&w1, &w2, l, 2, true).unwrap(), vec![(0, 2)]);
    }
}

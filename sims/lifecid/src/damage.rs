//! Damage spreading for TriLife v5/v7.x (subcommand v5damage).
//!
//! Each run is a pair of replicas on the GPU with the same Philox key, so both copies see identical
//! update noise (draws depend only on key, cell and step). The pair starts from one grid; after `burn`
//! steps one cell of the twin is flipped (half the runs: a live cell -> empty; half: an empty cell next to
//! a live one -> random A/B/C, or the --init-species type) and both are run for
//! `steps` more steps. Every `every` steps the two grids are read back and compared:
//!   D   = number of cells whose type differs (low 3 bits),
//!   R2  = mean squared torus distance of the differing cells from the flipped cell.
//! The damage has healed for good once D = 0 (same state, same noise from then on).
//! Patch mode (`init_board` + `patch` > 0, no burn-in): the reference starts from the given board, the twin from
//! the same board with a disc (radius `patch`, board centre) of the seed's random soup; R2 is measured from the
//! centre. With `log_compares` > 0 the twins are compared at log-spaced steps, each with a partner 2 steps later,
//! and Na = cells that changed in the twin but not in the reference between consecutive compares is recorded;
//! a pair stops once Na = 0 at `quiet_stop` consecutive partner compares ("quiet_step").
//! One JSON line per run.

use crate::gpu::Gpu;
use crate::philox::effective_prob;
use crate::v5::{self, RepV5, V5Gpu, V5, MAX_BLOCK};
use crate::v5proto::seed_key;
use rayon::prelude::*;
use serde_json::json;
use std::io::Write;
use std::time::Instant;

pub struct DamageOpts {
    pub l: usize,
    pub burn: u32,
    pub steps: u32,
    pub every: u32,
    pub model: V5,
    pub init_species: u8,
    pub max_bytes: u64,
    pub rule: String,
    pub init_board: Option<std::sync::Arc<Vec<u8>>>,
    pub init_board_name: Option<String>,
    pub patch: f64,
    pub log_compares: usize,
    pub quiet_stop: usize,
}

fn mix(mut z: u64) -> u64 {
    crate::philox::splitmix64({
        z ^= 0xDA3A_6E00_0000_0000;
        z
    })
}

fn step_n(g: &mut V5Gpu, n: u32) -> Vec<Vec<[u64; v5::NCOUNTS]>> {
    let mut out = vec![];
    let mut left = n;
    while left > 0 {
        let k = left.min(MAX_BLOCK);
        out.extend(g.step_block(k));
        left -= k;
    }
    out
}

pub fn run(points: &[[f64; 3]], alphas: &[f64], seeds: &[u64], gpu: &Gpu, o: &DamageOpts, out: &str) {
    let l = o.l;
    let cells = l * l;
    let n = cells as f64;
    let max_pairs = (V5Gpu::max_reps(gpu, l, o.max_bytes) / 2).max(1);
    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(out).expect("open out");
    for &alpha in alphas {
        let a_eff = effective_prob(alpha);
        let runs: Vec<([f64; 3], u64)> = points.iter().flat_map(|p| seeds.iter().map(move |&s| (*p, s))).collect();
        for chunk in runs.chunks(max_pairs) {
            let t0 = Instant::now();
            let r = chunk.len();
            let models: Vec<V5> = chunk.iter().map(|(w, _)| V5 { w: *w, ..o.model }).collect();
            let keys: Vec<[u32; 2]> = chunk.iter().map(|(_, s)| seed_key(*s)).collect();
            let reps = |k: usize| RepV5::new(&models[k].thresholds(alpha), keys[k]);
            // burn-in on one copy per run
            let mut init = Vec::with_capacity(r * cells);
            for (k, (_, s)) in chunk.iter().enumerate() {
                let g = v5::init_grid(l, models[k].density, seed_key(*s));
                if o.init_species > 0 {
                    init.extend(g.into_iter().map(|v| if v != 0 { o.init_species } else { 0 }));
                } else {
                    init.extend(g);
                }
            }
            let mut burn_alive = vec![true; r];
            let patch_mode = o.init_board.is_some() && o.patch > 0.0;
            assert!(!patch_mode || o.burn == 0, "patch mode runs without burn-in");
            let burned = if patch_mode {
                let b = o.init_board.as_ref().unwrap();
                let mut v = Vec::with_capacity(r * cells);
                for _ in 0..r {
                    v.extend(b.iter().map(|x| x & 7));
                }
                v
            } else if o.burn > 0 {
                let mut g = V5Gpu::new(gpu, l, (0..r).map(reps).collect(), &init);
                let cs = step_n(&mut g, o.burn);
                // unstable cells in the last burn step's input state
                for i in 0..r {
                    burn_alive[i] = cs.last().unwrap()[i][0] > 0;
                }
                g.read_all()
            } else {
                std::mem::take(&mut init) // patch mode never gets here, so its soup stays in `init`
            };
            // pairs: replica 2i = reference, 2i+1 = twin with one flipped cell
            let mut pair = Vec::with_capacity(2 * r * cells);
            let mut flip = vec![(0usize, 0u8, 0u8); r];
            for i in 0..r {
                let g = &burned[i * cells..(i + 1) * cells];
                if patch_mode {
                    let soup = &init[i * cells..(i + 1) * cells];
                    let (c, r2) = (l as f64 / 2.0, o.patch * o.patch);
                    let tw: Vec<u8> = g.iter().enumerate().map(|(k, &v)| {
                        let (dx, dy) = ((k % l) as f64 + 0.5 - c, (k / l) as f64 + 0.5 - c);
                        if dx * dx + dy * dy < r2 { soup[k] & 7 } else { v }
                    }).collect();
                    pair.extend_from_slice(g);
                    pair.extend_from_slice(&tw);
                    flip[i] = ((l / 2) * l + l / 2, 0, 0);
                    continue;
                }
                let h = mix(chunk[i].1 ^ ((alpha * 1e6) as u64) << 20);
                // half the runs: a live cell -> empty; the other half: an empty cell with a live neighbour ->
                // live (random A/B/C, or the --init-species type). Uniform cell if there is no such cell.
                let want_live = (h >> 63) == 1;
                let cand: Vec<usize> = (0..cells)
                    .filter(|&c| {
                        if want_live {
                            g[c] & 7 != 0
                        } else {
                            g[c] & 7 == 0 && v5::nbrs(l, c).iter().any(|&q| g[q] & 7 != 0)
                        }
                    })
                    .collect();
                let c = if cand.is_empty() { (h % cells as u64) as usize } else { cand[(h % cand.len() as u64) as usize] };
                let old = g[c] & 7;
                let new = if old != 0 { 0 } else if o.init_species > 0 { o.init_species } else { 1 + ((h >> 40) % 3) as u8 };
                let mut tw = g.to_vec();
                tw[c] = new; // flags of the old occupant cleared
                pair.extend_from_slice(g);
                pair.extend_from_slice(&tw);
                flip[i] = (c, old, new);
            }
            drop(burned);
            let mut g = V5Gpu::new(gpu, l, (0..2 * r).map(|j| reps(j / 2)).collect(), &pair);
            g.t = o.burn; // same noise as an unbroken run
            drop(pair);
            let mut ts: Vec<u32> = vec![];
            let mut dser: Vec<Vec<u32>> = vec![vec![]; r];
            let mut rser: Vec<Vec<f32>> = vec![vec![]; r];
            let mut aser: Vec<Vec<f32>> = vec![vec![]; r]; // reference activity (changed cells / N, last step of block)
            let mut healed: Vec<Option<u32>> = vec![None; r];
            let mut dead: [Vec<Option<u32>>; 2] = [vec![None; r], vec![None; r]];
            let mut dmax = vec![0u32; r];
            let mut t = o.burn;
            let end = o.burn + o.steps;
            // compare schedule: every `every` steps, or log-spaced with a partner 2 steps later
            let sched: Vec<u32> = if o.log_compares > 0 {
                let n = o.log_compares;
                let mut v: Vec<u32> = (0..n).flat_map(|k| {
                    let x = (o.steps as f64).powf(k as f64 / (n - 1).max(1) as f64).round() as u32;
                    [x, x + 2]
                }).map(|x| (o.burn + x).min(end)).collect();
                v.push(end);
                v.sort();
                v.dedup();
                v
            } else {
                vec![]
            };
            let mut si = 0usize;
            let mut prev: Option<Vec<u8>> = None;
            let mut tprev = t;
            let mut naser: Vec<Vec<u32>> = vec![vec![]; r];
            let mut quiet_run = vec![0usize; r];
            let mut quiet: Vec<Option<u32>> = vec![None; r];
            while t < end {
                let k = if o.log_compares > 0 {
                    while si < sched.len() && sched[si] <= t {
                        si += 1;
                    }
                    sched.get(si).map(|&x| x - t).unwrap_or(end - t)
                } else {
                    o.every.min(end - t)
                };
                let cs = step_n(&mut g, k);
                t += k;
                for i in 0..r {
                    for side in 0..2 {
                        if dead[side][i].is_none() && cs.iter().any(|row| row[2 * i + side][0] == 0 && healed[i].is_none()) {
                            dead[side][i] = Some(t);
                        }
                    }
                }
                let cur = g.read_all();
                let na: Vec<u32> = match &prev {
                    Some(p) => (0..r)
                        .into_par_iter()
                        .map(|i| {
                            if healed[i].is_some() || quiet[i].is_some() {
                                return 0;
                            }
                            let (a0, a1) = (&p[2 * i * cells..(2 * i + 1) * cells], &cur[2 * i * cells..(2 * i + 1) * cells]);
                            let (b0, b1) = (&p[(2 * i + 1) * cells..(2 * i + 2) * cells], &cur[(2 * i + 1) * cells..(2 * i + 2) * cells]);
                            (0..cells).filter(|&c| (b0[c] & 7) != (b1[c] & 7) && (a0[c] & 7) == (a1[c] & 7)).count() as u32
                        })
                        .collect(),
                    None => vec![0; r],
                };
                let gap = t - tprev;
                let res: Vec<(u32, f32)> = (0..r)
                    .into_par_iter()
                    .map(|i| {
                        if healed[i].is_some() {
                            return (0, 0.0);
                        }
                        let a = &cur[2 * i * cells..(2 * i + 1) * cells];
                        let b = &cur[(2 * i + 1) * cells..(2 * i + 2) * cells];
                        let (cx, cy) = ((flip[i].0 % l) as i64, (flip[i].0 / l) as i64);
                        let (mut d, mut s2) = (0u32, 0f64);
                        for c in 0..cells {
                            if (a[c] & 7) != (b[c] & 7) {
                                d += 1;
                                let (x, y) = ((c % l) as i64, (c / l) as i64);
                                let dx = (x - cx).rem_euclid(l as i64);
                                let dy = (y - cy).rem_euclid(l as i64);
                                let dx = dx.min(l as i64 - dx) as f64;
                                let dy = dy.min(l as i64 - dy) as f64;
                                s2 += dx * dx + dy * dy;
                            }
                        }
                        (d, if d > 0 { (s2 / d as f64) as f32 } else { 0.0 })
                    })
                    .collect();
                ts.push(t);
                for i in 0..r {
                    naser[i].push(na[i]);
                    if o.log_compares > 0 && prev.is_some() && gap <= 2 && healed[i].is_none() && quiet[i].is_none() {
                        quiet_run[i] = if na[i] == 0 { quiet_run[i] + 1 } else { 0 };
                        if o.quiet_stop > 0 && quiet_run[i] >= o.quiet_stop {
                            quiet[i] = Some(t);
                            g.set_done(2 * i);
                            g.set_done(2 * i + 1);
                        }
                    }
                    let (d, r2) = res[i];
                    dser[i].push(d);
                    rser[i].push(r2);
                    aser[i].push(cs.last().unwrap()[2 * i][7] as f32 / n as f32);
                    dmax[i] = dmax[i].max(d);
                    if d == 0 && healed[i].is_none() {
                        healed[i] = Some(t);
                        g.set_done(2 * i);
                        g.set_done(2 * i + 1);
                    }
                    if dead[0][i].is_some() && dead[1][i].is_some() {
                        g.set_done(2 * i);
                        g.set_done(2 * i + 1);
                    }
                }
                tprev = t;
                prev = if o.log_compares > 0 { Some(cur) } else { None };
            }
            for i in 0..r {
                let (w, s) = chunk[i];
                let rec = json!({
                    "protocol": "v5damage", "rules": o.rule, "attack_p": o.model.attack_p, "det_pick": o.model.det_pick, "w": w, "alpha": alpha, "alpha_eff": a_eff, "seed": s, "L": l,
                    "init_species": o.init_species, "burn": o.burn, "steps": o.steps, "every": o.every,
                    "burn_alive": burn_alive[i], "flip": {"cell": flip[i].0, "from": flip[i].1, "to": flip[i].2},
                    "healed_step": healed[i], "ref_frozen_step": dead[0][i], "twin_frozen_step": dead[1][i],
                    "D_max": dmax[i], "D_final": dser[i].last(),
                    "t": ts, "D": dser[i], "R2": rser[i], "act": aser[i],
                    "init_board": o.init_board_name, "patch": o.patch, "Na": naser[i], "quiet_step": quiet[i],
                });
                writeln!(f, "{rec}").unwrap();
            }
            f.flush().unwrap();
            eprintln!("[v5damage] alpha {alpha}: {r} pairs in {:.1}s", t0.elapsed().as_secs_f64());
        }
    }
}

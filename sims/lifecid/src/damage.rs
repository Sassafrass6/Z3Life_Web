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
            let burned = if o.burn > 0 {
                let mut g = V5Gpu::new(gpu, l, (0..r).map(reps).collect(), &init);
                let cs = step_n(&mut g, o.burn);
                // unstable cells in the last burn step's input state
                for i in 0..r {
                    burn_alive[i] = cs.last().unwrap()[i][0] > 0;
                }
                g.read_all()
            } else {
                init
            };
            // pairs: replica 2i = reference, 2i+1 = twin with one flipped cell
            let mut pair = Vec::with_capacity(2 * r * cells);
            let mut flip = vec![(0usize, 0u8, 0u8); r];
            for i in 0..r {
                let g = &burned[i * cells..(i + 1) * cells];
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
            while t < end {
                let k = o.every.min(end - t);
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
            }
            for i in 0..r {
                let (w, s) = chunk[i];
                let rec = json!({
                    "protocol": "v5damage", "rules": o.rule, "w": w, "alpha": alpha, "alpha_eff": a_eff, "seed": s, "L": l,
                    "init_species": o.init_species, "burn": o.burn, "steps": o.steps, "every": o.every,
                    "burn_alive": burn_alive[i], "flip": {"cell": flip[i].0, "from": flip[i].1, "to": flip[i].2},
                    "healed_step": healed[i], "ref_frozen_step": dead[0][i], "twin_frozen_step": dead[1][i],
                    "D_max": dmax[i], "D_final": dser[i].last(),
                    "t": ts, "D": dser[i], "R2": rser[i], "act": aser[i],
                });
                writeln!(f, "{rec}").unwrap();
            }
            f.flush().unwrap();
            eprintln!("[v5damage] alpha {alpha}: {r} pairs in {:.1}s", t0.elapsed().as_secs_f64());
        }
    }
}

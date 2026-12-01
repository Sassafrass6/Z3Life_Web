//! One active patch injected into a frozen field of isolated 2x2 blocks (RPS2 v2), on a torus.
//!
//! Background: either `n` synthetic isolated blocks at random positions (each 2x2 block's composition
//! drawn from the birth weights, rejecting the two unstable mixes 3A+1B and 3B+1C; blocks kept far enough
//! apart that they cannot interact), or a frozen configuration read from a recorded frame. The background
//! is verified to have no unstable cell. A disc of radius r around the centre is cleared and filled with a
//! random patch (each cell live with probability `seed_density`, species drawn from the birth weights).
//! At log-spaced times (updates per cell) each run records the number of active (unstable) cells, the sum of
//! their squared distances from the centre, and how many of the original blocks are still isolated blocks
//! in place. A run ends when activity dies out or reaches within 8 cells of the half-width (escaped).

use crate::philox::{splitmix64, SplitMix};
use crate::rps::{self, Rps2, RpsGrid, RpsTh};
use rayon::prelude::*;

pub struct InjectSpec {
    pub model: Rps2,
    pub alpha: f64,
    pub l: usize,
    pub blocks_per_1000: Option<f64>,
    pub background: Option<Vec<u8>>, // row-major 0..3 (frozen frame)
    pub seed_radius: f64,
    pub seed_density: f64,
    pub tau_max: f64,
    pub checkpoints: Vec<f64>,
}

pub struct RunResult {
    pub died_tau: Option<f64>,
    pub escaped_tau: Option<f64>,
    /// per checkpoint: (active cells, sum of squared distances, blocks still in place) if alive at that time
    pub cp: Vec<Option<(u64, f64, u64)>>,
    pub n_blocks0: u64,
}

fn put(g: &mut RpsGrid, r: usize, c: usize, v: u8) {
    let (i, j) = (r * g.w + c / 64, c % 64);
    let m = !(1u64 << j);
    g.a[i] &= m;
    g.b[i] &= m;
    g.c[i] &= m;
    match v {
        1 => g.a[i] |= 1 << j,
        2 => g.b[i] |= 1 << j,
        3 => g.c[i] |= 1 << j,
        _ => {}
    }
}

fn species(rng: &mut SplitMix, w: &[f64; 3]) -> u8 {
    let u = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
    if u < w[0] { 1 } else if u < w[0] + w[1] { 2 } else { 3 }
}

/// Mask (row-major bools) of unstable cells.
fn unstable_cells(g: &RpsGrid) -> Vec<bool> {
    let (l, w) = (g.l, g.w);
    let mut out = vec![false; l * l];
    for r in 0..l {
        let ru = (r + l - 1) % l;
        let rd = (r + 1) % l;
        for i in 0..w {
            let u = rps::eval(rps::tri(&g.a, ru, r, rd, w), rps::tri(&g.b, ru, r, rd, w), rps::tri(&g.c, ru, r, rd, w), rps::tri(&g.f, ru, r, rd, w), i).unstable;
            let mut x = u;
            while x != 0 {
                let j = x.trailing_zeros() as usize;
                x &= x - 1;
                out[r * l + i * 64 + j] = true;
            }
        }
    }
    out
}

fn one_run(spec: &InjectSpec, run: u64) -> RunResult {
    let l = spec.l;
    let mut rng = SplitMix(splitmix64(0x1A7E_C7 ^ run.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    let mut g = RpsGrid::empty(l);
    let cen = (l / 2) as f64;
    let clear = spec.seed_radius + 6.0;
    let mut blocks: Vec<(usize, usize)> = vec![];
    if let Some(bg) = &spec.background {
        for r in 0..l {
            for c in 0..l {
                let v = bg[r * l + c];
                let (dr, dc) = (r as f64 - cen, c as f64 - cen);
                if v != 0 && dr * dr + dc * dc > clear * clear {
                    put(&mut g, r, c, v);
                }
            }
        }
    } else if let Some(nb) = spec.blocks_per_1000 {
        let target = (nb * (l * l) as f64 / 1000.0).round() as usize;
        // occupancy grid for exclusion: a block at (r, c) reserves rows r-2..r+3, cols c-2..c+3
        let mut occ = vec![false; l * l];
        let mut tries = 0;
        while blocks.len() < target && tries < target * 200 + 1000 {
            tries += 1;
            let r = rng.below(l as u64) as usize;
            let c = rng.below(l as u64) as usize;
            let (dr, dc) = (r as f64 + 0.5 - cen, c as f64 + 0.5 - cen);
            if dr * dr + dc * dc < (clear + 3.0) * (clear + 3.0) {
                continue;
            }
            let mut free = true;
            'o: for a in 0..6 {
                for b in 0..6 {
                    if occ[((r + l + a - 2) % l) * l + (c + l + b - 2) % l] {
                        free = false;
                        break 'o;
                    }
                }
            }
            if !free {
                continue;
            }
            let comp: [u8; 4] = loop {
                let q = [0; 4].map(|_| species(&mut rng, &spec.model.w));
                let na = q.iter().filter(|&&v| v == 1).count();
                let nb_ = q.iter().filter(|&&v| v == 2).count();
                let nc = q.iter().filter(|&&v| v == 3).count();
                if !((na == 3 && nb_ == 1) || (nb_ == 3 && nc == 1)) {
                    break q;
                }
            };
            for (k, (a, b)) in [(0, 0), (0, 1), (1, 0), (1, 1)].iter().enumerate() {
                put(&mut g, (r + a) % l, (c + b) % l, comp[k]);
            }
            for a in 0..6 {
                for b in 0..6 {
                    occ[((r + l + a - 2) % l) * l + (c + l + b - 2) % l] = true;
                }
            }
            blocks.push((r, c));
        }
    }
    // blocks present before injection (by position), for the "still in place" count
    let x0 = g.to_bytes();
    let iso0 = rps::count_isolated_blocks(&x0, l);
    let block_pos: Vec<(usize, usize)> = if blocks.is_empty() {
        let mut v = vec![];
        for r in 0..l {
            for c in 0..l {
                if is_isolated(&x0, l, r, c) {
                    v.push((r, c));
                }
            }
        }
        v
    } else {
        blocks.clone()
    };
    let bg_unstable = unstable_cells(&g).iter().filter(|&&u| u).count();
    assert!(bg_unstable == 0, "background is not frozen ({bg_unstable} unstable cells)");
    let _ = iso0;
    // seed patch
    let rr = spec.seed_radius;
    for r in 0..l {
        for c in 0..l {
            let (dr, dc) = (r as f64 + 0.5 - cen, c as f64 + 0.5 - cen);
            if dr * dr + dc * dc <= rr * rr {
                let live = ((rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64) < spec.seed_density;
                put(&mut g, r, c, if live { species(&mut rng, &spec.model.w) } else { 0 });
            }
        }
    }
    let th: RpsTh = spec.model.thresholds(spec.alpha);
    let key = splitmix64(0x5EED_1A7E ^ run);
    let alpha_eff = crate::philox::effective_prob(spec.alpha);
    let mut nxt = RpsGrid::empty(l);
    let mut cp = vec![None; spec.checkpoints.len()];
    let mut ci = 0;
    let n_steps = (spec.tau_max / alpha_eff).ceil() as u32;
    let lim = (l as f64 / 2.0 - 8.0).powi(2);
    for t in 0..=n_steps {
        let tau = t as f64 * alpha_eff;
        let at_cp = ci < cp.len() && tau >= spec.checkpoints[ci];
        // cheap death check every step via the step's unstable count; full measurement at checkpoints
        if at_cp {
            let un = unstable_cells(&g);
            let (mut n, mut d2, mut maxr) = (0u64, 0f64, 0f64);
            for r in 0..l {
                for c in 0..l {
                    if un[r * l + c] {
                        let dr = r as f64 + 0.5 - cen;
                        let dc = c as f64 + 0.5 - cen;
                        let q = dr * dr + dc * dc;
                        n += 1;
                        d2 += q;
                        maxr = maxr.max(q);
                    }
                }
            }
            let x = g.to_bytes();
            let still = block_pos.iter().filter(|&&(r, c)| is_isolated(&x, l, r, c)).count() as u64;
            while ci < cp.len() && tau >= spec.checkpoints[ci] {
                cp[ci] = Some((n, d2, still));
                ci += 1;
            }
            if n == 0 {
                return RunResult { died_tau: Some(tau), escaped_tau: None, cp, n_blocks0: block_pos.len() as u64 };
            }
            if maxr > lim {
                return RunResult { died_tau: None, escaped_tau: Some(tau), cp, n_blocks0: block_pos.len() as u64 };
            }
        }
        if t == n_steps {
            break;
        }
        let cnt = rps::step(&g, &mut nxt, &th, key, t);
        std::mem::swap(&mut g, &mut nxt);
        if cnt[0] == 0 {
            // the state before this step was already frozen
            while ci < cp.len() {
                ci += 1;
            }
            return RunResult { died_tau: Some(tau), escaped_tau: None, cp, n_blocks0: block_pos.len() as u64 };
        }
    }
    RunResult { died_tau: None, escaped_tau: None, cp, n_blocks0: block_pos.len() as u64 }
}

fn is_isolated(x: &[u8], l: usize, r: usize, c: usize) -> bool {
    let at = |a: usize, b: usize| x[(a % l) * l + (b % l)];
    if at(r, c) == 0 || at(r, c + 1) == 0 || at(r + 1, c) == 0 || at(r + 1, c + 1) == 0 {
        return false;
    }
    for dr in 0..4usize {
        for dc in 0..4usize {
            if (1..3).contains(&dr) && (1..3).contains(&dc) {
                continue;
            }
            if at(r + l - 1 + dr, c + l - 1 + dc) != 0 {
                return false;
            }
        }
    }
    true
}

pub fn run_many(spec: &InjectSpec, runs: u64, base: u64) -> Vec<RunResult> {
    (0..runs).into_par_iter().map(|k| one_run(spec, base * 1_000_003 + k)).collect()
}

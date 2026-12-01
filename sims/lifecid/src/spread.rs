//! Spreading from a small random seed on an unbounded plane (CPU, many runs in parallel).
//!
//! Each run starts from an s x s Bernoulli(1/2) patch and only a bounding box of the live
//! cells (plus a margin) is stored and updated. Random update masks come from Philox keyed
//! by absolute plane coordinates, so the result does not depend on how the box moves.
//! At every integer tau = alpha t the run records N (live cells) and the sum of squared
//! distances of live cells from the seed centre.
//! Outputs per (rule, alpha): survival counts P(tau), sum N(tau), sum R^2 (cell-weighted).

use crate::philox::{bern32, key_of, threshold, T_INIT};
use crate::rule::{apply_sliced, Rule};
use rayon::prelude::*;

const ORIGIN: i64 = 1 << 30; // absolute coordinate of the seed's top-left cell (multiple of 64)

struct Box2 {
    r0: i64,       // absolute row of row 0
    c0w: i64,      // absolute u64-word index of word 0 (columns 64 c0w ..)
    h: usize,
    w: usize,      // u64 words per row
    cells: Vec<u64>,
}

impl Box2 {
    fn bbox(&self) -> Option<(usize, usize, usize, usize)> {
        // (row_min, row_max, word_min, word_max) of live cells
        let mut rmin = usize::MAX;
        let mut rmax = 0;
        let mut wmin = usize::MAX;
        let mut wmax = 0;
        for r in 0..self.h {
            let row = &self.cells[r * self.w..(r + 1) * self.w];
            for (i, &x) in row.iter().enumerate() {
                if x != 0 {
                    rmin = rmin.min(r);
                    rmax = rmax.max(r);
                    wmin = wmin.min(i);
                    wmax = wmax.max(i);
                }
            }
        }
        if rmin == usize::MAX { None } else { Some((rmin, rmax, wmin, wmax)) }
    }

    /// Re-frame so that live cells sit at least `mr` rows and one full word from every edge.
    fn reframe(&mut self, bb: (usize, usize, usize, usize), mr: usize) {
        let (rmin, rmax, wmin, wmax) = bb;
        let need = rmin < 2 || rmax + 2 >= self.h || wmin < 1 || wmax + 1 >= self.w;
        let wasteful = self.h > 4 * (rmax - rmin + 1 + 2 * mr) + 64;
        if !need && !wasteful {
            return;
        }
        let nh = rmax - rmin + 1 + 2 * mr;
        let nw = wmax - wmin + 1 + 2;
        let mut nc = vec![0u64; nh * nw];
        for r in rmin..=rmax {
            for i in wmin..=wmax {
                nc[(r - rmin + mr) * nw + (i - wmin + 1)] = self.cells[r * self.w + i];
            }
        }
        self.r0 += rmin as i64 - mr as i64;
        self.c0w += wmin as i64 - 1;
        self.h = nh;
        self.w = nw;
        self.cells = nc;
    }
}

#[inline(always)]
fn add(s: &mut [u64; 4], x: u64) {
    let mut c = x;
    for k in 0..4 {
        let t = s[k] & c;
        s[k] ^= c;
        c = t;
    }
}

fn step_open(b: &Box2, rule: &Rule, p: u32, all: bool, key: [u32; 2], t: u32) -> Vec<u64> {
    let (h, w) = (b.h, b.w);
    let mut out = vec![0u64; h * w];
    let zero = vec![0u64; w];
    for r in 0..h {
        let up: &[u64] = if r > 0 { &b.cells[(r - 1) * w..r * w] } else { &zero };
        let mid = &b.cells[r * w..(r + 1) * w];
        let dn: &[u64] = if r + 1 < h { &b.cells[(r + 1) * w..(r + 2) * w] } else { &zero };
        if up.iter().all(|&x| x == 0) && mid.iter().all(|&x| x == 0) && dn.iter().all(|&x| x == 0) {
            continue;
        }
        let ar = (b.r0 + r as i64) as u32;
        for i in 0..w {
            let g = |row: &[u64], j: isize| if j < 0 || j as usize >= w { 0 } else { row[j as usize] };
            let ii = i as isize;
            let west = |row: &[u64]| (row[i] << 1) | (g(row, ii - 1) >> 63);
            let east = |row: &[u64]| (row[i] >> 1) | (g(row, ii + 1) << 63);
            let mut s = [0u64; 4];
            add(&mut s, west(up));
            add(&mut s, up[i]);
            add(&mut s, east(up));
            add(&mut s, west(mid));
            add(&mut s, east(mid));
            add(&mut s, west(dn));
            add(&mut s, dn[i]);
            add(&mut s, east(dn));
            let x = mid[i];
            let u = apply_sliced(rule, x, s) ^ x;
            if u == 0 {
                out[r * w + i] = x;
                continue;
            }
            let aw = ((b.c0w + i as i64) * 2) as u32;
            let mask = if all {
                !0
            } else {
                let lo = if u as u32 != 0 { bern32(p, key, aw, ar, t) as u64 } else { 0 };
                let hi = if (u >> 32) as u32 != 0 { bern32(p, key, aw + 1, ar, t) as u64 } else { 0 };
                lo | hi << 32
            };
            out[r * w + i] = x ^ (u & mask);
        }
    }
    out
}

pub struct SpreadResult {
    pub runs: u64,
    pub surv: Vec<u64>,
    pub n_sum: Vec<f64>,
    pub r2_sum: Vec<f64>, // sum over runs and live cells of squared distance
    pub escaped: u64,     // runs stopped because the box exceeded max_box
}

/// One run; returns per-integer-tau (N, sum d^2) while alive, and whether it escaped.
fn one_run(rule: &Rule, alpha: f64, seed: u64, tau_max: usize, seed_size: usize, max_box: usize) -> (Vec<(u64, f64)>, bool) {
    let (p, all) = threshold(alpha);
    let key = key_of(seed);
    let (dp, _) = threshold(0.5);
    // seed patch: rows ORIGIN.., cols ORIGIN.. ; box with margins
    let mr = 3usize;
    let mut b = Box2 { r0: ORIGIN - mr as i64, c0w: ORIGIN / 64 - 1, h: seed_size + 2 * mr, w: 3, cells: vec![0; (seed_size + 2 * mr) * 3] };
    let patch_mask: u64 = if seed_size >= 64 { !0 } else { (1u64 << seed_size) - 1 };
    for r in 0..seed_size {
        let ar = (ORIGIN + r as i64) as u32;
        let aw = (ORIGIN / 64 * 2) as u32;
        let v = bern32(dp, key, aw, ar, T_INIT) as u64 & patch_mask;
        b.cells[(r + mr) * 3 + 1] = v;
    }
    if b.cells.iter().all(|&x| x == 0) {
        b.cells[mr * 3 + 1] = 1;
    }
    let centre = (ORIGIN as f64 + seed_size as f64 / 2.0, ORIGIN as f64 + seed_size as f64 / 2.0);
    let alpha_eff = if all { 1.0 } else { p as f64 / 4294967296.0 };
    let n_steps = (tau_max as f64 / alpha_eff).ceil() as u64;
    let mut rec: Vec<(u64, f64)> = Vec::with_capacity(tau_max + 1);
    let mut last_te = 0usize;
    for t in 1..=n_steps {
        let bb = match b.bbox() {
            Some(bb) => bb,
            None => return (rec, false),
        };
        b.reframe(bb, mr);
        if b.h > max_box || b.w * 64 > max_box {
            return (rec, true);
        }
        b.cells = step_open(&b, rule, p, all, key, (t - 1) as u32);
        let te = (t as f64 * alpha_eff).floor() as usize;
        if te != last_te {
            last_te = te;
            let (mut nn, mut d2) = (0u64, 0.0f64);
            for r in 0..b.h {
                let dr = (b.r0 + r as i64) as f64 - centre.0;
                for i in 0..b.w {
                    let mut x = b.cells[r * b.w + i];
                    while x != 0 {
                        let j = x.trailing_zeros() as i64;
                        x &= x - 1;
                        let dc = ((b.c0w + i as i64) * 64 + j) as f64 - centre.1;
                        nn += 1;
                        d2 += dr * dr + dc * dc;
                    }
                }
            }
            if nn == 0 {
                return (rec, false);
            }
            while rec.len() < te {
                rec.push((nn, d2)); // te jumps by at most one for alpha <= 1
            }
        }
    }
    (rec, false)
}

pub fn run_spread(rule: &Rule, alpha: f64, runs: u64, tau_max: usize, seed_size: usize, max_box: usize, key_of_run: impl Fn(u64) -> u64 + Sync) -> SpreadResult {
    let init = || SpreadResult { runs: 0, surv: vec![0; tau_max + 1], n_sum: vec![0.0; tau_max + 1], r2_sum: vec![0.0; tau_max + 1], escaped: 0 };
    (0..runs)
        .into_par_iter()
        .map(|k| {
            let (rec, esc) = one_run(rule, alpha, key_of_run(k), tau_max, seed_size, max_box);
            let mut r = init();
            r.runs = 1;
            r.escaped = esc as u64;
            for (j, &(nn, d2)) in rec.iter().enumerate() {
                let te = j + 1;
                if te <= tau_max {
                    r.surv[te] += 1;
                    r.n_sum[te] += nn as f64;
                    r.r2_sum[te] += d2;
                }
            }
            r
        })
        .reduce(init, |mut a, b| {
            a.runs += b.runs;
            a.escaped += b.escaped;
            for j in 0..=tau_max {
                a.surv[j] += b.surv[j];
                a.n_sum[j] += b.n_sum[j];
                a.r2_sum[j] += b.r2_sum[j];
            }
            a
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cpu::{CpuSim, Grid};

    /// Open-plane runs agree with a big torus as long as nothing reaches the edge (alpha = 1:
    /// the random field differs between the two engines, so compare deterministically).
    #[test]
    fn open_plane_matches_torus_synchronously() {
        let rule = Rule::parse("B36/S23").unwrap();
        let l = 256;
        // glider + R-pentomino-ish pattern near the centre
        let pts = [(100, 100), (101, 101), (102, 99), (102, 100), (102, 101), (120, 130), (120, 131), (121, 129), (121, 130), (122, 130)];
        let mut g = Grid::new(l);
        for &(r, c) in &pts {
            g.set(r, c, true);
        }
        let mut sim = CpuSim::new(rule, 1.0, l, 0.0, 0);
        sim.cur = g;
        let mut b = Box2 { r0: 0, c0w: 0, h: l, w: l / 64, cells: sim.cur.cells.clone() };
        for t in 0..60 {
            sim.step();
            let bb = b.bbox().unwrap();
            b.reframe(bb, 3);
            b.cells = step_open(&b, &rule, 0, true, [0, 0], t);
            // compare live-cell sets
            let mut a: Vec<(i64, i64)> = vec![];
            for r in 0..b.h {
                for c in 0..b.w * 64 {
                    if b.cells[r * b.w + c / 64] >> (c % 64) & 1 == 1 {
                        a.push((b.r0 + r as i64, b.c0w * 64 + c as i64));
                    }
                }
            }
            let mut e: Vec<(i64, i64)> = vec![];
            for r in 0..l {
                for c in 0..l {
                    if sim.cur.get(r, c) {
                        e.push((r as i64, c as i64));
                    }
                }
            }
            a.sort();
            assert_eq!(a, e, "t={t}");
        }
    }
}

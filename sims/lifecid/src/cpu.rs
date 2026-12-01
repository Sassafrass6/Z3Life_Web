//! Bit-packed, multithreaded CPU engine for alpha-asynchronous Life-like rules on an
//! L x L torus. One u64 holds 64 cells of a row; bit j of word i is column 64 i + j.
//! The random update mask of each 32-cell half-word comes from the same Philox
//! stream the GPU uses, so trajectories are identical on both backends.

use crate::philox::{bern32, key_of, threshold, T_INIT};
use crate::rule::{apply_sliced, Rule};
use rayon::prelude::*;

#[derive(Clone)]
pub struct Grid {
    pub l: usize,
    pub w: usize, // u64 words per row
    pub cells: Vec<u64>,
}

impl Grid {
    pub fn new(l: usize) -> Grid {
        assert!(l % 64 == 0 && l >= 64, "CPU engine needs L to be a multiple of 64");
        Grid { l, w: l / 64, cells: vec![0; l * l / 64] }
    }

    /// Bernoulli(d0) product state from the Philox stream (step = T_INIT).
    pub fn random(l: usize, d0: f64, seed: u64) -> Grid {
        let mut g = Grid::new(l);
        let (p, all) = threshold(d0);
        let key = key_of(seed);
        let w = g.w;
        g.cells.par_chunks_mut(w).enumerate().for_each(|(r, row)| {
            for (i, x) in row.iter_mut().enumerate() {
                *x = if all {
                    !0
                } else {
                    bern32(p, key, 2 * i as u32, r as u32, T_INIT) as u64
                        | (bern32(p, key, 2 * i as u32 + 1, r as u32, T_INIT) as u64) << 32
                };
            }
        });
        g
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> bool {
        self.cells[r * self.w + c / 64] >> (c % 64) & 1 == 1
    }

    pub fn set(&mut self, r: usize, c: usize, v: bool) {
        let i = r * self.w + c / 64;
        if v { self.cells[i] |= 1 << (c % 64) } else { self.cells[i] &= !(1 << (c % 64)) }
    }

    pub fn popcount(&self) -> u64 {
        self.cells.iter().map(|x| x.count_ones() as u64).sum()
    }

    /// Row-major 0/1 bytes.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = vec![0u8; self.l * self.l];
        out.par_chunks_mut(self.l).enumerate().for_each(|(r, row)| {
            for (c, v) in row.iter_mut().enumerate() {
                *v = (self.cells[r * self.w + c / 64] >> (c % 64) & 1) as u8;
            }
        });
        out
    }

    pub fn from_bytes(l: usize, b: &[u8]) -> Grid {
        let mut g = Grid::new(l);
        for r in 0..l {
            for c in 0..l {
                if b[r * l + c] != 0 {
                    g.set(r, c, true);
                }
            }
        }
        g
    }

    /// Reinterpret GPU u32 words (same bit layout on little-endian machines).
    pub fn from_u32_words(l: usize, words: &[u32]) -> Grid {
        let mut g = Grid::new(l);
        for (i, x) in g.cells.iter_mut().enumerate() {
            *x = words[2 * i] as u64 | (words[2 * i + 1] as u64) << 32;
        }
        g
    }

    pub fn to_u32_words(&self) -> Vec<u32> {
        let mut v = Vec::with_capacity(self.cells.len() * 2);
        for &x in &self.cells {
            v.push(x as u32);
            v.push((x >> 32) as u32);
        }
        v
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

/// (rule output, unstable mask) for word i of row r.
#[inline(always)]
fn eval_word(rule: &Rule, up: &[u64], mid: &[u64], dn: &[u64], i: usize) -> (u64, u64) {
    let w = mid.len();
    let il = if i == 0 { w - 1 } else { i - 1 };
    let ir = if i + 1 == w { 0 } else { i + 1 };
    // west neighbour of column c is c - 1: shift left, carry in bit 63 of the word to the left
    let west = |row: &[u64]| (row[i] << 1) | (row[il] >> 63);
    let east = |row: &[u64]| (row[i] >> 1) | (row[ir] << 63);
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
    let f = apply_sliced(rule, x, s);
    (f, f ^ x)
}

pub struct StepStats {
    pub unstable: u64, // cells the rule would change, in the state before the step
    pub alive: u64,    // live cells in the state before the step
}

/// One alpha-asynchronous step src -> dst at step index t.
pub fn step(src: &Grid, dst: &mut Grid, rule: &Rule, alpha: f64, seed: u64, t: u32) -> StepStats {
    let (p, all) = threshold(alpha);
    let key = key_of(seed);
    let (l, w) = (src.l, src.w);
    let (un, al) = dst
        .cells
        .par_chunks_mut(w)
        .enumerate()
        .map(|(r, out)| {
            let up = &src.cells[((r + l - 1) % l) * w..][..w];
            let mid = &src.cells[r * w..][..w];
            let dn = &src.cells[((r + 1) % l) * w..][..w];
            let (mut un, mut al) = (0u64, 0u64);
            for i in 0..w {
                let (_, u) = eval_word(rule, up, mid, dn, i);
                let x = mid[i];
                al += x.count_ones() as u64;
                if u == 0 {
                    out[i] = x;
                    continue;
                }
                un += u.count_ones() as u64;
                let mask = if all {
                    !0u64
                } else {
                    let lo = if u as u32 != 0 { bern32(p, key, 2 * i as u32, r as u32, t) as u64 } else { 0 };
                    let hi = if (u >> 32) as u32 != 0 { bern32(p, key, 2 * i as u32 + 1, r as u32, t) as u64 } else { 0 };
                    lo | hi << 32
                };
                out[i] = x ^ (u & mask);
            }
            (un, al)
        })
        .reduce(|| (0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
    StepStats { unstable: un, alive: al }
}

/// Unstable-cell mask of a configuration (f(x) != x).
pub fn unstable_mask(g: &Grid, rule: &Rule) -> Grid {
    let (l, w) = (g.l, g.w);
    let mut out = Grid::new(l);
    out.cells.par_chunks_mut(w).enumerate().for_each(|(r, o)| {
        let up = &g.cells[((r + l - 1) % l) * w..][..w];
        let mid = &g.cells[r * w..][..w];
        let dn = &g.cells[((r + 1) % l) * w..][..w];
        for i in 0..w {
            o[i] = eval_word(rule, up, mid, dn, i).1;
        }
    });
    out
}

/// A simulation on the CPU: state, scratch buffer, step counter.
pub struct CpuSim {
    pub rule: Rule,
    pub alpha: f64,
    pub seed: u64,
    pub t: u32,
    pub cur: Grid,
    nxt: Grid,
}

impl CpuSim {
    pub fn new(rule: Rule, alpha: f64, l: usize, d0: f64, seed: u64) -> CpuSim {
        let cur = Grid::random(l, d0, seed);
        let nxt = Grid::new(l);
        CpuSim { rule, alpha, seed, t: 0, cur, nxt }
    }
    pub fn step(&mut self) -> StepStats {
        let s = step(&self.cur, &mut self.nxt, &self.rule, self.alpha, self.seed, self.t);
        std::mem::swap(&mut self.cur, &mut self.nxt);
        self.t += 1;
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_step(g: &[u8], l: usize, rule: &Rule) -> Vec<u8> {
        let mut out = vec![0u8; l * l];
        for r in 0..l {
            for c in 0..l {
                let mut n = 0;
                for dr in [l - 1, 0, 1] {
                    for dc in [l - 1, 0, 1] {
                        if dr == 0 && dc == 0 {
                            continue;
                        }
                        n += g[((r + dr) % l) * l + (c + dc) % l] as u32;
                    }
                }
                out[r * l + c] = rule.next(g[r * l + c] == 1, n) as u8;
            }
        }
        out
    }

    #[test]
    fn synchronous_matches_naive() {
        for rs in ["B3/S23", "B36/S125", "B2/S", "B3678/S34678", "B1357/S1357", "B12345678/S012345678"] {
            let rule = Rule::parse(rs).unwrap();
            for &l in &[64usize, 128, 192] {
                let mut sim = CpuSim::new(rule, 1.0, l, 0.37, 42);
                let mut ref_ = sim.cur.to_bytes();
                for _ in 0..20 {
                    let un_ref: u64 = naive_step(&ref_, l, &rule).iter().zip(&ref_).filter(|(a, b)| a != b).count() as u64;
                    let st = sim.step();
                    ref_ = naive_step(&ref_, l, &rule);
                    assert_eq!(st.unstable, un_ref, "{rs} L={l}");
                    assert_eq!(sim.cur.to_bytes(), ref_, "{rs} L={l}");
                }
            }
        }
    }

    #[test]
    fn async_only_changes_unstable_cells_at_rate_alpha() {
        let rule = Rule::parse("B2/S").unwrap();
        let l = 256;
        let mut sim = CpuSim::new(rule, 0.4, l, 0.5, 7);
        let (mut changed, mut unstable) = (0u64, 0u64);
        for _ in 0..30 {
            let before = sim.cur.to_bytes();
            let f = naive_step(&before, l, &rule);
            let st = sim.step();
            let after = sim.cur.to_bytes();
            for k in 0..l * l {
                if after[k] != before[k] {
                    assert_eq!(after[k], f[k]);
                    changed += 1;
                }
            }
            unstable += st.unstable;
        }
        let rate = changed as f64 / unstable as f64;
        assert!((rate - 0.4).abs() < 0.01, "rate {rate}");
    }
}

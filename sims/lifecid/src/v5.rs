//! TriLife v5 (RULES_v5.md; variant V5 of the browser app, main.js): three species A, B, C on a Life
//! body with inherited births and weighted attacks, plus three product types G (from A), P (from B),
//! O (from C). One byte per cell: bits 0-2 the type (0 empty, 1 A, 2 B, 3 C, 4 O, 5 P, 6 G),
//! bit 3 FRESH_C. Each step has two passes, as in main.js: product survival flags for every cell
//! from the grid at the start of the step, then the proposals.
//!
//! Randomness: one Philox4x32 call per cell and step, counter (cell, t, STREAM, 0) under the
//! replica key, giving four words used as
//!   r0  update test (alpha),                 r1  three-way tie pick of an inherited birth,
//!   r2  attack success (p_S = w_S / max w),  r3  coin between two conversion candidates.
//! main.js draws the same events with Math.random (the same probabilities, drawn in the same
//! situations); the GPU engine (v5.wgsl) uses the same words, so CPU and GPU are bit-identical.

use crate::philox::{T_INIT, philox4x32, threshold};
use rayon::prelude::*;

pub const EMPTY: u8 = 0;
pub const A: u8 = 1;
pub const B: u8 = 2;
pub const C: u8 = 3;
pub const O: u8 = 4;
pub const P: u8 = 5;
pub const G: u8 = 6;
pub const FRESH: u8 = 8;
pub const NTYPES: usize = 7;
pub const TYPE_NAMES: [&str; 7] = ["empty", "A", "B", "C", "O", "P", "G"];

pub const PARENT: [u8; 7] = [0, 0, 0, 0, C, B, A];
pub const KILLERS: [[u8; 2]; 7] = [[0, 0], [0, 0], [0, 0], [0, 0], [A, G], [C, O], [B, P]];
pub const REVERTER: [u8; 7] = [0, 0, 0, 0, P, G, O];
pub const SURVIVOR_PRODUCT: [u8; 4] = [0, P, O, G];
/// for s = A, B, C: its own product (A+G, B+P, C+O)
pub const OWN_PRODUCT: [u8; 4] = [0, G, P, O];

/// Philox counter word 2 for the v5 streams.
pub const STREAM: u32 = 0x5635_0000;

/// Rule parameters (product options as the app's panel; defaults are the app's defaults).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct V5 {
    pub w: [f64; 3],
    pub lo: u32,
    pub hi: u32,
    pub kill: u32,
    /// initial live fraction, split equally between A, B, C
    pub density: f64,
    /// v5.1 (RULES_v5.1.md): births decided by the weighted vote score(T) = parents of T x w_T
    pub weighted_births: bool,
    /// v5.2 (RULES_v5.2.md): plain pincer (two opposite C neighbours, fresh or not); no FRESH_C is kept
    pub plain_pincer: bool,
    /// v7.3 (RULES_v7.3.md) family roles with decay 0: P survives on 2-3 where w_B > 1/3, a surviving P
    /// cannibalises a neighbouring B with probability ramp(w_B), an original next to its own product
    /// survives on 2-4; up to three conversions picked uniformly. Needs weighted births + plain pincer.
    pub v7: bool,
    /// v7.4 (RULES_v7.4.md): v7.3, but a G neighbour counts toward the 3 live neighbours of a birth and is
    /// never a parent; with only G neighbours nothing is born. Needs v7.
    pub green_no_vote: bool,
    /// Symmetry lab (BRIEF_symmetry_lab.md): per-family switches replacing the fixed v7.3/v7.4 roles.
    /// Needs weighted births, plain pincer and v7 (parent-product support); decay is not implemented (delta = 0).
    pub lab: Option<Lab>,
    /// attack-success override (pA, pB, pC) replacing w_S / max(w); the birth vote still uses w (None = rules as written)
    pub attack_p: Option<[f64; 3]>,
    /// test switch: every tie-break draw (birth-vote tie, neighbour pick, conversion pick) takes the first option
    pub det_pick: bool,
}

/// Per-family rule switches, index 0 = A+G, 1 = B+P, 2 = C+O.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lab {
    /// the product counts as a parent of its family in births
    pub parent: [bool; 3],
    /// the family attacks the next species by pincer (two opposite neighbours) instead of by 3+ count
    pub pincer: [bool; 3],
    /// the product survives on 2-3 family neighbours where w_family > 1/3 (else lo..hi)
    pub liquid: [bool; 3],
    /// an original touching a surviving product of its own family becomes that product, prob ramp(w_family)
    pub cannibal: [bool; 3],
}

impl Lab {
    pub const CORE: Lab = Lab { parent: [true; 3], pincer: [false; 3], liquid: [false; 3], cannibal: [false; 3] };
    pub const V73: Lab = Lab { parent: [true; 3], pincer: [false, false, true], liquid: [false, true, false], cannibal: [false, true, false] };
    pub const V74: Lab = Lab { parent: [false, true, true], ..Lab::V73 };
    /// "PPP,III,LLL,CCC": four groups of three 0/1 digits (A+G, B+P, C+O) for parent, pincer, liquid, cannibal;
    /// or a preset name: core, v7.3, v7.4.
    pub fn parse(s: &str) -> Result<Lab, String> {
        match s {
            "core" => return Ok(Lab::CORE),
            "v7.3" => return Ok(Lab::V73),
            "v7.4" => return Ok(Lab::V74),
            _ => {}
        }
        let g: Vec<&str> = s.split(',').collect();
        if g.len() != 4 || g.iter().any(|x| x.len() != 3 || !x.chars().all(|c| c == '0' || c == '1')) {
            return Err(format!("lab switches must look like 011,001,010,010 (parent,pincer,liquid,cannibal), got {s}"));
        }
        let b = |x: &str| -> [bool; 3] {
            let c: Vec<bool> = x.chars().map(|c| c == '1').collect();
            [c[0], c[1], c[2]]
        };
        Ok(Lab { parent: b(g[0]), pincer: b(g[1]), liquid: b(g[2]), cannibal: b(g[3]) })
    }
    pub fn tag(&self) -> String {
        let b = |x: [bool; 3]| x.iter().map(|&v| if v { '1' } else { '0' }).collect::<String>();
        format!("{},{},{},{}", b(self.parent), b(self.pincer), b(self.liquid), b(self.cannibal))
    }
    /// The rotation A -> B -> C -> A: every row shifts one column to the right.
    pub fn rotated(&self) -> Lab {
        let r = |x: [bool; 3]| [x[2], x[0], x[1]];
        Lab { parent: r(self.parent), pincer: r(self.pincer), liquid: r(self.liquid), cannibal: r(self.cannibal) }
    }
    pub fn is_symmetric(&self) -> bool {
        [self.parent, self.pincer, self.liquid, self.cannibal].iter().all(|x| x[0] == x[1] && x[1] == x[2])
    }
}

/// v7.1 ramp: 0 at or below 1/3, rising linearly to 1 at the corner.
pub fn ramp(w: f64) -> f64 {
    ((w - 1.0 / 3.0) / (2.0 / 3.0)).clamp(0.0, 1.0)
}

impl Default for V5 {
    fn default() -> Self {
        V5 { w: [1.0 / 3.0; 3], lo: 1, hi: 4, kill: 2, density: 0.4, weighted_births: false, plain_pincer: false, v7: false, green_no_vote: false, lab: None, attack_p: None, det_pick: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct V5Th {
    pub alpha: (u32, bool),
    pub pa: (u32, bool),
    pub pb: (u32, bool),
    pub pc: (u32, bool),
    pub lo: u32,
    pub hi: u32,
    pub kill: u32,
    /// v5.1 birth table: for each folded parent composition (index [`comp_index`]) 3 bits = the types
    /// (A, B, C) tied for the highest score; 0 = every score 0 (fall back to the majority rule).
    /// None for v5.
    pub vote: Option<u32>,
    /// v5.2 plain pincer, no FRESH_C
    pub plain: bool,
    /// v7.3 roles
    pub v7: bool,
    /// per family (0 = A+G, 1 = B+P, 2 = C+O), as the symmetry lab; the fixed variants map onto these:
    /// bit f of `pmask`: the family's product is a birth parent (v7.4: G is not)
    pub pmask: u8,
    /// bit f of `pinc`: the family attacks by pincer (v5-v7.4: C only)
    pub pinc: u8,
    /// product survival range (lo, hi) of family f's product (v7.3: P on 2-3 where w_B > 1/3)
    pub prange: [(u32, u32); 3],
    /// cannibalism probability ramp(w_f) of family f (v7.3: B only), (0, false) when off
    pub cann: [(u32, bool); 3],
    /// birth tables for 2 parents (bits 0-17, index [`comp_index_n`] with n = 2) and 1 (bits 18-26), when some
    /// product is not a parent
    pub vote2: u32,
    /// `V5::det_pick`: the r[1] draw is replaced by 0 (first option of every pick)
    pub det: bool,
}

/// Index 0..10 of a folded parent composition (cA, cB, cC = 3 - cA - cB).
#[inline(always)]
pub fn comp_index(ca: u32, cb: u32) -> u32 {
    [0, 4, 7, 9][ca as usize] + cb
}

/// Index of a composition of n parents (cA, cB, cC = n - cA - cB): n = 3 as [`comp_index`]; n = 2: 0..6; n = 1: 0..3.
#[inline(always)]
pub fn comp_index_n(n: u32, ca: u32, cb: u32) -> u32 {
    let mut base = 0;
    for a in 0..ca {
        base += n - a + 1;
    }
    base + cb
}

/// main.js weightedVote on folded counts: scores cnt x w in type order, 1e-12 tolerance, ties kept.
pub fn vote_table(w: &[f64; 3]) -> u32 {
    vote_table_n(w, 3)
}

/// The vote table for births with n parents (3 bits per composition, index [`comp_index_n`]).
pub fn vote_table_n(w: &[f64; 3], n: u32) -> u32 {
    let mut tab = 0u32;
    for ca in 0..=n {
        for cb in 0..=n - ca {
            let c = [ca, cb, n - ca - cb];
            let (mut best, mut set) = (0.0f64, 0u32);
            for t in 0..3 {
                if c[t] == 0 {
                    continue;
                }
                let sc = c[t] as f64 * w[t];
                if sc > best + 1e-12 {
                    best = sc;
                    set = 1 << t;
                } else if sc > 0.0 && (sc - best).abs() <= 1e-12 {
                    set |= 1 << t;
                }
            }
            tab |= set << (3 * comp_index_n(n, ca, cb));
        }
    }
    tab
}

impl V5 {
    pub fn attack_probs(&self) -> [f64; 3] {
        if let Some(p) = self.attack_p {
            return p;
        }
        let m = self.w[0].max(self.w[1]).max(self.w[2]);
        [self.w[0] / m, self.w[1] / m, self.w[2] / m]
    }
    pub fn thresholds(&self, alpha: f64) -> V5Th {
        let p = self.attack_probs();
        assert!(!self.v7 || (self.weighted_births && self.plain_pincer), "v7.3 builds on v5.2");
        assert!(!self.green_no_vote || self.v7, "v7.4 builds on v7.3");
        let lab = match self.lab {
            Some(l) => {
                assert!(self.weighted_births && self.plain_pincer && self.v7, "the symmetry lab builds on v7.3");
                l
            }
            None => Lab {
                parent: [!self.green_no_vote, true, true],
                pincer: [false, false, true],
                liquid: [false, self.v7, false],
                cannibal: [false, self.v7, false],
            },
        };
        let mask = |x: [bool; 3]| x.iter().enumerate().fold(0u8, |m, (f, &v)| m | (v as u8) << f);
        let pmask = mask(lab.parent);
        let prange = std::array::from_fn(|f| if lab.liquid[f] && self.w[f] > 1.0 / 3.0 { (2, 3) } else { (self.lo, self.hi) });
        let cann = std::array::from_fn(|f| if lab.cannibal[f] { threshold(ramp(self.w[f])) } else { (0, false) });
        V5Th { alpha: threshold(alpha), pa: threshold(p[0]), pb: threshold(p[1]), pc: threshold(p[2]), lo: self.lo, hi: self.hi, kill: self.kill, vote: if self.weighted_births { Some(vote_table(&self.w)) } else { None }, plain: self.plain_pincer,
            v7: self.v7, pmask, pinc: mask(lab.pincer), prange, cann,
            vote2: if pmask != 7 { vote_table_n(&self.w, 2) | vote_table_n(&self.w, 1) << 18 } else { 0 }, det: self.det_pick }
    }
}

#[inline(always)]
fn hit(th: (u32, bool), r: u32) -> bool {
    th.1 || r < th.0
}
#[inline(always)]
fn possible(th: (u32, bool)) -> bool {
    th.1 || th.0 > 0
}
#[inline(always)]
fn mulhi3(r: u32) -> u8 {
    ((r as u64 * 3) >> 32) as u8
}

#[inline(always)]
pub fn draws(key: [u32; 2], cell: u32, t: u32) -> [u32; 4] {
    philox4x32([cell, t, STREAM, 0], key)
}

/// Initial grid: each cell live with probability `density`, species A, B, C uniform.
pub fn init_grid(l: usize, density: f64, key: [u32; 2]) -> Vec<u8> {
    let th = threshold(density);
    (0..l * l)
        .into_par_iter()
        .map(|i| {
            let r = draws(key, i as u32, T_INIT);
            if hit(th, r[0]) { 1 + mulhi3(r[1]) } else { EMPTY }
        })
        .collect()
}

/// Neighbours in main.js order N, S, W, E, NW, SE, NE, SW (opposite pairs adjacent), torus.
#[inline(always)]
pub fn nbrs(l: usize, i: usize) -> [usize; 8] {
    let (y, x) = (i / l, i % l);
    let ym = if y == 0 { l - 1 } else { y - 1 } * l;
    let yp = if y + 1 == l { 0 } else { y + 1 } * l;
    let y0 = y * l;
    let xm = if x == 0 { l - 1 } else { x - 1 };
    let xp = if x + 1 == l { 0 } else { x + 1 };
    [ym + x, yp + x, y0 + xm, y0 + xp, ym + xm, yp + xp, ym + xp, yp + xm]
}

/// Survival flag of the product at cell i (0 for A, B, C and empty cells).
#[inline(always)]
pub fn product_flag(src: &[u8], l: usize, i: usize, th: &V5Th) -> u8 {
    let t = src[i] & 7;
    if t <= C {
        return 0;
    }
    let mut cnt = [0u32; NTYPES];
    for j in nbrs(l, i) {
        cnt[(src[j] & 7) as usize] += 1;
    }
    let own = cnt[PARENT[t as usize] as usize] + cnt[t as usize];
    let [k1, k2] = KILLERS[t as usize];
    let killers = cnt[k1 as usize] + cnt[k2 as usize];
    let (lo, hi) = th.prange[prod_family(t)];
    (own >= lo && own <= hi && killers < th.kill) as u8
}

pub fn product_flags(src: &[u8], l: usize, th: &V5Th) -> Vec<u8> {
    (0..l * l).into_par_iter().map(|i| product_flag(src, l, i, th)).collect()
}

/// Family index (0 = A+G, 1 = B+P, 2 = C+O) of a product type O, P, G.
#[inline(always)]
pub fn prod_family(t: u8) -> usize {
    (G - t) as usize
}

#[inline(always)]
fn fold(v: u8) -> u8 {
    if v > C { PARENT[v as usize] } else { v }
}

/// Inherited birth (prodBirth off): products count as their parent species; majority of the three
/// parents, or on a three-way tie the pick-th live neighbour in neighbour order.
#[inline(always)]
fn inherit(cnt: &[u32; NTYPES], src: &[u8], nb: &[usize; 8], r1: u32, th: &V5Th) -> u8 {
    // products of families whose `pmask` bit is clear are not parents (v7.4: G)
    let pc = |f: usize, t: u8| if th.pmask >> f & 1 == 1 { cnt[t as usize] } else { 0 };
    let f = [cnt[A as usize] + pc(0, G), cnt[B as usize] + pc(1, P), cnt[C as usize] + pc(2, O)];
    let n = f[0] + f[1] + f[2];
    if n == 0 {
        return EMPTY;
    }
    let tab = match (th.vote, n) {
        (None, _) => None,
        (Some(t), 3) => Some(t >> (3 * comp_index(f[0], f[1]))),
        (Some(_), 2) => Some(th.vote2 >> (3 * comp_index_n(2, f[0], f[1]))),
        (Some(_), _) => Some(th.vote2 >> (18 + 3 * comp_index_n(1, f[0], f[1]))),
    };
    if let Some(tab) = tab {
        let set = tab & 7;
        if set != 0 {
            // uniform among the tied types
            let mut pick = ((r1 as u64 * set.count_ones() as u64) >> 32) as u32;
            for t in 0..3 {
                if set >> t & 1 == 1 {
                    if pick == 0 {
                        return t as u8 + 1;
                    }
                    pick -= 1;
                }
            }
        }
    }
    for s in 0..3 {
        if f[s] >= 2 {
            return s as u8 + 1;
        }
    }
    let mut pick = ((r1 as u64 * n as u64) >> 32) as u32;
    for &j in nb {
        let v = src[j] & 7;
        if v != EMPTY && !(v > C && th.pmask >> prod_family(v) & 1 == 0) {
            if pick == 0 {
                return fold(v);
            }
            pick -= 1;
        }
    }
    EMPTY
}

/// Plain pincer: on one of the four axes, both opposite neighbours are of species `sp`.
#[inline(always)]
fn plain_pincer(src: &[u8], nb: &[usize; 8], sp: u8) -> bool {
    (0..4).any(|k| src[nb[2 * k]] & 7 == sp && src[nb[2 * k + 1]] & 7 == sp)
}

/// Loose pincer (v5, v5.1): one opposite neighbour is FRESH_C and the other is C.
#[inline(always)]
fn loose_pincer(src: &[u8], nb: &[usize; 8]) -> bool {
    (0..4).any(|k| {
        let (a, b) = (src[nb[2 * k]], src[nb[2 * k + 1]]);
        (a & FRESH != 0 && b & 7 == C) || (b & FRESH != 0 && a & 7 == C)
    })
}

/// One cell's update. Returns (next byte with FRESH_C bit, unstable, changed): `unstable` = some
/// outcome of the random draws would change the cell if it were selected (deterministic, counted for
/// every cell); `changed` = the cell was selected and its state changed.
#[inline(always)]
pub fn step_cell(src: &[u8], flags: &[u8], l: usize, i: usize, th: &V5Th, key: [u32; 2], t: u32) -> (u8, bool, bool) {
    let s = src[i] & 7;
    let nb = nbrs(l, i);
    let mut cnt = [0u32; NTYPES];
    for &j in &nb {
        cnt[(src[j] & 7) as usize] += 1;
    }
    let live = 8 - cnt[0];
    let r = draws(key, i as u32, t);
    let selected = hit(th.alpha, r[0]);
    let r1 = if th.det { 0 } else { r[1] };
    let surv_nb = |ty: u8| nb.iter().any(|&j| src[j] & 7 == ty && flags[j] & 1 == 1);
    let (q, unstable) = if s > C {
        let q = if surv_nb(REVERTER[s as usize]) {
            PARENT[s as usize]
        } else if flags[i] & 1 == 1 {
            s
        } else {
            EMPTY
        };
        (q, q != s)
    } else if s == EMPTY {
        let np = |f: usize, s: u8, t: u8| cnt[s as usize] + if th.pmask >> f & 1 == 1 { cnt[t as usize] } else { 0 };
        let parents = np(0, A, G) + np(1, B, P) + np(2, C, O);
        (if live == 3 { inherit(&cnt, src, &nb, r1, th) } else { EMPTY }, live == 3 && parents > 0)
    } else {
        let support = th.v7 && cnt[OWN_PRODUCT[s as usize] as usize] > 0;
        let p = if live == 2 || live == 3 || (support && live == 4) { s } else { EMPTY };
        let mut cand = [0u8; 3];
        let mut k = 0;
        let mut can = p != s;
        // the attacker of s: B is attacked by A (family 0), C by B (1), A by C (2)
        let (fa, att, th_s, prod) = match s {
            B => (0, A, th.pa, G),
            C => (1, B, th.pb, P),
            _ => (2, C, th.pc, O),
        };
        let cond = if th.pinc >> fa & 1 == 1 {
            if th.plain { plain_pincer(src, &nb, att) } else { loose_pincer(src, &nb) }
        } else {
            cnt[att as usize] >= 3
        };
        if cond && possible(th_s) {
            can = true;
            if hit(th_s, r[2]) {
                cand[k] = prod;
                k += 1;
            }
        }
        let sp = SURVIVOR_PRODUCT[s as usize];
        if surv_nb(sp) {
            can = true;
            cand[k] = sp;
            k += 1;
        }
        // cannibalism (v7.3: B only): a surviving own product converts the original with probability ramp(w)
        let fs = (s - 1) as usize;
        if th.v7 && possible(th.cann[fs]) && surv_nb(OWN_PRODUCT[s as usize]) {
            can = true;
            if hit(th.cann[fs], r[3]) {
                cand[k] = OWN_PRODUCT[s as usize];
                k += 1;
            }
        }
        let q = match k {
            0 => p,
            1 => cand[0],
            _ if th.v7 => cand[((r1 as u64 * k as u64) >> 32) as usize],
            _ => cand[(r[3] >> 31) as usize],
        };
        (q, can)
    };
    if !selected {
        return (s, unstable, false);
    }
    (q | (((!th.plain && q == C && s != C) as u8) << 3), unstable, q != s)
}

/// Per-step counters: [unstable, A, B, C, O, P, G, changed] (types counted in the state before the step).
pub const NCOUNTS: usize = 8;

/// One synchronous step of the whole grid (both passes). Returns the counters.
pub fn step(src: &[u8], dst: &mut [u8], l: usize, th: &V5Th, key: [u32; 2], t: u32) -> [u64; NCOUNTS] {
    let flags = product_flags(src, l, th);
    dst.par_chunks_mut(l)
        .enumerate()
        .map(|(y, row)| {
            let mut c = [0u64; NCOUNTS];
            for x in 0..l {
                let i = y * l + x;
                let (v, u, ch) = step_cell(src, &flags, l, i, th, key, t);
                row[x] = v;
                c[0] += u as u64;
                let s = (src[i] & 7) as usize;
                if s > 0 {
                    c[s] += 1;
                }
                c[7] += ch as u64;
            }
            c
        })
        .reduce(|| [0u64; NCOUNTS], |mut a, b| {
            for k in 0..NCOUNTS {
                a[k] += b[k];
            }
            a
        })
}

/// Counters of a state without stepping (types only; unstable computed as in `step`).
pub fn counts(x: &[u8], l: usize, th: &V5Th) -> [u64; NCOUNTS] {
    let mut d = vec![0u8; x.len()];
    let mut c = step(x, &mut d, l, th, [0, 0], 0);
    c[7] = 0;
    c
}

pub struct V5Sim {
    pub l: usize,
    pub th: V5Th,
    pub key: [u32; 2],
    pub x: Vec<u8>,
    tmp: Vec<u8>,
    pub t: u32,
}

impl V5Sim {
    pub fn new(m: &V5, alpha: f64, l: usize, key: [u32; 2]) -> V5Sim {
        let x = init_grid(l, m.density, key);
        V5Sim { l, th: m.thresholds(alpha), key, tmp: vec![0; x.len()], x, t: 0 }
    }
    pub fn step(&mut self) -> [u64; NCOUNTS] {
        let c = step(&self.x, &mut self.tmp, self.l, &self.th, self.key, self.t);
        std::mem::swap(&mut self.x, &mut self.tmp);
        self.t += 1;
        c
    }
}

/// Isolated 2x2 blocks (four live cells whose 12-cell ring is empty), torus. Returns
/// [total, pure A, pure B, pure C, mixed A/B/C only, containing a product].
pub fn isolated_blocks(x: &[u8], l: usize) -> [u64; 6] {
    let mut c = [0u64; 6];
    let at = |r: usize, k: usize| x[(r % l) * l + (k % l)] & 7;
    for r in 0..l {
        for k in 0..l {
            let cells = [at(r, k), at(r, k + 1), at(r + 1, k), at(r + 1, k + 1)];
            if cells.contains(&0) {
                continue;
            }
            let mut clear = true;
            'ring: for dr in 0..4usize {
                for dk in 0..4usize {
                    if (1..3).contains(&dr) && (1..3).contains(&dk) {
                        continue;
                    }
                    if at(r + l - 1 + dr, k + l - 1 + dk) != 0 {
                        clear = false;
                        break 'ring;
                    }
                }
            }
            if !clear {
                continue;
            }
            c[0] += 1;
            if cells.iter().any(|&v| v > C) {
                c[5] += 1;
            } else if cells.iter().all(|&v| v == cells[0]) {
                c[cells[0] as usize] += 1;
            } else {
                c[4] += 1;
            }
        }
    }
    c
}

// ======================================================================== GPU

use crate::gpu::Gpu;
use bytemuck::{Pod, Zeroable};
use std::sync::mpsc;
use wgpu::util::DeviceExt;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
pub struct RepV5 {
    pub alpha: u32,
    pub pa: u32,
    pub pb: u32,
    pub pc: u32,
    /// bit0 alpha = 1, bit1 done, bit2 pA = 1, bit3 pB = 1, bit4 pC = 1
    pub flags: u32,
    pub key0: u32,
    pub key1: u32,
    /// lo | hi << 8 | kill << 16
    pub prod: u32,
    /// v5.1 birth table (see V5Th::vote); used when flags bit 5 is set
    pub vote: u32,
    /// vote tables for 2 and 1 parents (used when some product is not a parent)
    pub vote2: u32,
    /// per-family switches: parent mask bits 0-2, pincer mask bits 3-5, cannibalism probability 1 bits 6-8
    pub lab: u32,
    /// product survival ranges lo | hi << 4 per family, family f in bits 8f..8f+7
    pub prange: u32,
    /// cannibalism thresholds of families A+G, B+P, C+O
    pub cann_a: u32,
    pub cann_b: u32,
    pub cann_c: u32,
}

impl RepV5 {
    pub fn new(th: &V5Th, key: [u32; 2]) -> RepV5 {
        RepV5 {
            alpha: th.alpha.0,
            pa: th.pa.0,
            pb: th.pb.0,
            pc: th.pc.0,
            flags: th.alpha.1 as u32 | (th.pa.1 as u32) << 2 | (th.pb.1 as u32) << 3 | (th.pc.1 as u32) << 4 | (th.vote.is_some() as u32) << 5 | (th.plain as u32) << 6 | (th.v7 as u32) << 7 | (th.det as u32) << 8,
            key0: key[0],
            key1: key[1],
            prod: th.lo | th.hi << 8 | th.kill << 16,
            vote: th.vote.unwrap_or(0),
            vote2: th.vote2,
            lab: th.pmask as u32 | (th.pinc as u32) << 3 | (th.cann[0].1 as u32) << 6 | (th.cann[1].1 as u32) << 7 | (th.cann[2].1 as u32) << 8,
            prange: (0..3).fold(0, |a, f| a | (th.prange[f].0 | th.prange[f].1 << 4) << (8 * f)),
            cann_a: th.cann[0].0,
            cann_b: th.cann[1].0,
            cann_c: th.cann[2].0,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GlobalV5 {
    l: u32,
    r: u32,
    cpr: u32,
    nwg_x: u32,
}

pub const MAX_BLOCK: u32 = 512;

pub struct V5Gpu<'a> {
    gpu: &'a Gpu,
    pub l: usize,
    pub r: usize,
    reps: Vec<RepV5>,
    rep_buf: wgpu::Buffer,
    state: [wgpu::Buffer; 2],
    counts: wgpu::Buffer,
    counts_read: wgpu::Buffer,
    params: wgpu::Buffer,
    bind: [wgpu::BindGroup; 2],
    pipe_flags: wgpu::ComputePipeline,
    pipe_step: wgpu::ComputePipeline,
    align: u64,
    cur: usize,
    pub t: u32,
    nwg: (u32, u32),
    dirty: bool,
}

fn read_buffer(gpu: &Gpu, buf: &wgpu::Buffer, bytes: u64) -> Vec<u32> {
    let slice = buf.slice(0..bytes);
    let (tx, rx) = mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    gpu.device.poll(wgpu::PollType::wait_indefinitely()).expect("poll");
    rx.recv().unwrap().expect("map");
    let v = bytemuck::cast_slice::<u8, u32>(&slice.get_mapped_range().expect("mapped range")).to_vec();
    buf.unmap();
    v
}

impl<'a> V5Gpu<'a> {
    /// Largest batch for lattice size l within the device's buffer limit and `max_bytes`.
    pub fn max_reps(gpu: &Gpu, l: usize, max_bytes: u64) -> usize {
        let per = (l * l * 4) as u64;
        (gpu.max_buffer_bytes().min(max_bytes) / per).max(1) as usize
    }

    /// `cells`: concatenated initial grids (one byte per cell, l*l per replica).
    pub fn new(gpu: &'a Gpu, l: usize, reps: Vec<RepV5>, cells: &[u8]) -> V5Gpu<'a> {
        assert!((l * l) % 256 == 0, "v5 GPU engine needs l*l divisible by 256");
        let r = reps.len();
        assert_eq!(cells.len(), r * l * l);
        let dev = &gpu.device;
        let words: Vec<u32> = cells.iter().map(|&v| v as u32).collect();
        let usage = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let s0 = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("v5 state0"), contents: bytemuck::cast_slice(&words), usage });
        let s1 = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("v5 state1"), size: (words.len() * 4) as u64, usage, mapped_at_creation: false });
        let flg = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("v5 flags"), size: (words.len() * 4) as u64, usage: wgpu::BufferUsages::STORAGE, mapped_at_creation: false });
        drop(words);
        let rep_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("v5 reps"),
            contents: bytemuck::cast_slice(&reps),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });
        let cbytes = (MAX_BLOCK as usize * r * NCOUNTS * 4) as u64;
        let counts = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("v5 counts"),
            size: cbytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let counts_read = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("v5 counts_read"), size: cbytes, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let align = dev.limits().min_uniform_buffer_offset_alignment.max(16) as u64;
        let params = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("v5 params"), size: MAX_BLOCK as u64 * align, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let total_wg = ((r * l * l) / 256) as u32;
        let nwg_x = total_wg.min(32768);
        let nwg_y = total_wg.div_ceil(nwg_x);
        let global = GlobalV5 { l: l as u32, r: r as u32, cpr: (l * l) as u32, nwg_x };
        let gbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("v5 global"), contents: bytemuck::bytes_of(&global), usage: wgpu::BufferUsages::UNIFORM });

        let entry = |b: u32, ty: wgpu::BindingType| wgpu::BindGroupLayoutEntry { binding: b, visibility: wgpu::ShaderStages::COMPUTE, ty, count: None };
        let storage = |ro: bool| wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: ro }, has_dynamic_offset: false, min_binding_size: None };
        let layout = dev.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("v5"),
            entries: &[
                entry(0, storage(true)),
                entry(1, storage(false)),
                entry(2, storage(false)),
                entry(3, storage(true)),
                entry(4, storage(false)),
                entry(5, wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: true, min_binding_size: wgpu::BufferSize::new(16) }),
                entry(6, wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None }),
            ],
        });
        let pl = dev.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("v5"), bind_group_layouts: &[Some(&layout)], ..Default::default() });
        let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("v5"), source: wgpu::ShaderSource::Wgsl(include_str!("v5.wgsl").into()) });
        let mk = |ep: &str| {
            dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(ep),
                layout: Some(&pl),
                module: &module,
                entry_point: Some(ep),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let pipe_flags = mk("flags_main");
        let pipe_step = mk("step_main");
        let mkb = |a: &wgpu::Buffer, b: &wgpu::Buffer| {
            dev.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("v5"),
                layout: &layout,
                entries: &[
                    wgpu::BindGroupEntry { binding: 0, resource: a.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 1, resource: b.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 2, resource: flg.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 3, resource: rep_buf.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 4, resource: counts.as_entire_binding() },
                    wgpu::BindGroupEntry {
                        binding: 5,
                        resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &params, offset: 0, size: wgpu::BufferSize::new(16) }),
                    },
                    wgpu::BindGroupEntry { binding: 6, resource: gbuf.as_entire_binding() },
                ],
            })
        };
        let bind = [mkb(&s0, &s1), mkb(&s1, &s0)];
        V5Gpu { gpu, l, r, reps, rep_buf, state: [s0, s1], counts, counts_read, params, bind, pipe_flags, pipe_step, align, cur: 0, t: 0, nwg: (nwg_x, nwg_y), dirty: false }
    }

    /// Replace replica i's rule parameters (e.g. new weights) from the next block on; keeps its stopped flag.
    pub fn set_rep(&mut self, i: usize, rep: RepV5) {
        let done = self.reps[i].flags & 2;
        self.reps[i] = rep;
        self.reps[i].flags |= done;
        self.dirty = true;
    }

    /// Stop updating replica i (it keeps its state; its counters read 0 from the next block on).
    pub fn set_done(&mut self, i: usize) {
        if self.reps[i].flags & 2 == 0 {
            self.reps[i].flags |= 2;
            self.dirty = true;
        }
    }

    /// Advance all replicas by k steps. Returns counts[j][i] for the state before step j of the block.
    pub fn step_block(&mut self, k: u32) -> Vec<Vec<[u64; NCOUNTS]>> {
        assert!(k >= 1 && k <= MAX_BLOCK);
        let gpu = self.gpu;
        if self.dirty {
            gpu.queue.write_buffer(&self.rep_buf, 0, bytemuck::cast_slice(&self.reps));
            self.dirty = false;
        }
        let mut p = vec![0u8; (k as u64 * self.align) as usize];
        for j in 0..k {
            let o = (j as u64 * self.align) as usize;
            p[o..o + 4].copy_from_slice(&(self.t + j).to_le_bytes());
            p[o + 4..o + 8].copy_from_slice(&j.to_le_bytes());
        }
        gpu.queue.write_buffer(&self.params, 0, &p);
        let cbytes = (k as usize * self.r * NCOUNTS * 4) as u64;
        // short submissions (Windows TDR): ~5e8 cell-updates per submission
        let cells = (self.r * self.l * self.l) as u64;
        let chunk = ((500_000_000u64 / cells.max(1)) as u32).clamp(1, k);
        let mut j0 = 0u32;
        while j0 < k {
            let j1 = (j0 + chunk).min(k);
            let mut enc = gpu.device.create_command_encoder(&Default::default());
            if j0 == 0 {
                enc.clear_buffer(&self.counts, 0, Some(cbytes));
            }
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                for j in j0..j1 {
                    let off = [(j as u64 * self.align) as u32];
                    pass.set_bind_group(0, &self.bind[self.cur], &off);
                    pass.set_pipeline(&self.pipe_flags);
                    pass.dispatch_workgroups(self.nwg.0, self.nwg.1, 1);
                    pass.set_pipeline(&self.pipe_step);
                    pass.dispatch_workgroups(self.nwg.0, self.nwg.1, 1);
                    self.cur ^= 1;
                }
            }
            if j1 == k {
                enc.copy_buffer_to_buffer(&self.counts, 0, &self.counts_read, 0, Some(cbytes));
            }
            gpu.queue.submit([enc.finish()]);
            if j1 < k {
                gpu.device.poll(wgpu::PollType::wait_indefinitely()).expect("poll");
            }
            j0 = j1;
        }
        let raw = read_buffer(gpu, &self.counts_read, cbytes);
        self.t += k;
        (0..k as usize)
            .map(|j| {
                (0..self.r)
                    .map(|i| {
                        let o = (j * self.r + i) * NCOUNTS;
                        let mut c = [0u64; NCOUNTS];
                        for q in 0..NCOUNTS {
                            c[q] = raw[o + q] as u64;
                        }
                        c
                    })
                    .collect()
            })
            .collect()
    }

    /// Current grids of all replicas (one byte per cell, l*l per replica).
    pub fn read_all(&self) -> Vec<u8> {
        let gpu = self.gpu;
        let bytes = (self.r * self.l * self.l * 4) as u64;
        let staging = gpu.device.create_buffer(&wgpu::BufferDescriptor { label: Some("v5 snap"), size: bytes, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let mut enc = gpu.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.state[self.cur], 0, &staging, 0, Some(bytes));
        gpu.queue.submit([enc.finish()]);
        read_buffer(gpu, &staging, bytes).into_iter().map(|v| v as u8).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::philox::key_of;

    #[test]
    fn pure_a_is_life() {
        // A-only grid: no products, no attacks -> plain synchronous Life at alpha = 1
        let l = 32;
        let m = V5 { w: [1.0, 0.0, 0.0], ..Default::default() };
        let th = m.thresholds(1.0);
        let key = key_of(7);
        let mut x: Vec<u8> = init_grid(l, 0.35, key).into_iter().map(|v| if v != 0 { A } else { 0 }).collect();
        let mut y = vec![0u8; l * l];
        for t in 0..50 {
            let life: Vec<u8> = (0..l * l)
                .map(|i| {
                    let n = nbrs(l, i).iter().filter(|&&j| x[j] != 0).count();
                    if (x[i] != 0 && (n == 2 || n == 3)) || (x[i] == 0 && n == 3) { A } else { 0 }
                })
                .collect();
            step(&x, &mut y, l, &th, key, t);
            assert_eq!(y, life, "step {t}");
            std::mem::swap(&mut x, &mut y);
        }
    }

    #[test]
    fn vote_examples() {
        // RULES_v5.1.md section 2 (folded counts cA, cB, cC -> tied set, bit 0 = A)
        let at = |w: [f64; 3], c: [u32; 3]| (vote_table(&w) >> (3 * comp_index(c[0], c[1]))) & 7;
        let o = [1.0 / 3.0; 3];
        assert_eq!(at(o, [2, 1, 0]), 1);
        assert_eq!(at(o, [1, 1, 1]), 7);
        assert_eq!(at([1.0, 0.0, 0.0], [1, 2, 0]), 1);
        assert_eq!(at([1.0, 0.0, 0.0], [0, 2, 1]), 0); // all zero -> majority fallback
        assert_eq!(at([0.6, 0.2, 0.2], [1, 2, 0]), 1);
        assert_eq!(at([0.4, 0.3, 0.3], [1, 2, 0]), 2);
        assert_eq!(at([0.5, 0.25, 0.25], [1, 2, 0]), 3);
        // centre: identical to the v5 majority rule for every composition
        for ca in 0..=3u32 {
            for cb in 0..=3 - ca {
                let c = [ca, cb, 3 - ca - cb];
                let maj = (0..3).find(|&t| c[t] >= 2).map(|t| 1u32 << t).unwrap_or(7);
                assert_eq!(at(o, c), maj);
            }
        }
    }

    #[test]
    fn v74_births() {
        // RULES_v7.4.md sections 2 and 5: an empty cell with the given live neighbours, 4000 draws
        let l = 8;
        let i = 4 * l + 4;
        let nb = nbrs(l, i);
        let run = |w: [f64; 3], ns: &[u8]| -> ([u32; 7], bool) {
            let m = V5 { w, weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() };
            let th = m.thresholds(1.0);
            let mut x = vec![EMPTY; l * l];
            for (k, &v) in ns.iter().enumerate() {
                x[nb[2 * k]] = v; // N, W, NW, NE: never adjacent to each other's pincer axis
            }
            let fl = product_flags(&x, l, &th);
            let mut out = [0u32; 7];
            let mut unst = false;
            for t in 0..4000 {
                let (q, u, _) = step_cell(&x, &fl, l, i, &th, [7, 9], t);
                out[(q & 7) as usize] += 1;
                unst = u;
            }
            (out, unst)
        };
        let o = [1.0 / 3.0; 3];
        let (c, u) = run(o, &[G, G, G]);
        assert!(c[0] == 4000 && !u, "GGG stays empty and is not counted as able to change");
        assert_eq!(run(o, &[G, G, B]).0[B as usize], 4000);
        assert_eq!(run(o, &[G, G, O]).0[C as usize], 4000);
        let c = run(o, &[G, A, B]).0;
        assert!(c[A as usize] + c[B as usize] == 4000 && (c[A as usize] as i32 - 2000).abs() < 150, "GAB at the centre: A or B 50/50, got {c:?}");
        assert_eq!(run([0.5, 0.2, 0.3], &[G, A, B]).0[A as usize], 4000);
        assert_eq!(run(o, &[P, P, G]).0[B as usize], 4000);
        assert_eq!(run(o, &[G, G, G, A]).0[0], 4000);
        // all-zero weights among the parents: fallback copies the non-G parent
        assert_eq!(run([1.0, 0.0, 0.0], &[G, G, B]).0[B as usize], 4000);
        let c = run([1.0, 0.0, 0.0], &[G, B, C]).0;
        assert!(c[B as usize] + c[C as usize] == 4000 && c[B as usize] > 1800 && c[C as usize] > 1800, "fallback pick among B, C: {c:?}");
    }

    fn regression_cases() -> Vec<(V5, f64)> {
        let v74 = V5 { weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() };
        let v73 = V5 { weighted_births: true, plain_pincer: true, v7: true, ..Default::default() };
        vec![
            (V5::default(), 0.65),
            (V5 { w: [0.6, 0.3, 0.1], ..Default::default() }, 0.8),
            (V5 { w: [0.2, 0.3, 0.5], weighted_births: true, ..Default::default() }, 0.7),
            (V5 { w: [0.2, 0.3, 0.5], weighted_births: true, plain_pincer: true, ..Default::default() }, 0.8),
            (V5 { w: [1.0 / 3.0; 3], ..v73 }, 0.6),
            (V5 { w: [0.1, 0.6, 0.3], ..v73 }, 0.55),
            (V5 { w: [0.2, 0.45, 0.35], ..v73 }, 1.0),
            (V5 { w: [0.25, 0.5, 0.25], ..v73 }, 0.58),
            (V5 { w: [1.0 / 3.0; 3], ..v74 }, 0.6),
            (V5 { w: [0.5, 0.2, 0.3], ..v74 }, 0.65),
            (V5 { w: [0.25, 0.55, 0.2], ..v74 }, 0.7),
            (V5 { w: [0.4, 0.1, 0.5], ..v74 }, 0.58),
        ]
    }

    fn fnv(x: &[u8]) -> u64 {
        x.iter().fold(0xcbf29ce484222325u64, |h, &b| (h ^ b as u64).wrapping_mul(0x100000001b3))
    }

    /// Exact trajectories of the existing variants, recorded before the symmetry-lab refactor.
    #[test]
    fn regression_hashes() {
        let got: Vec<u64> = regression_cases()
            .iter()
            .enumerate()
            .map(|(k, (m, a))| {
                let mut s = V5Sim::new(m, *a, 64, key_of(500 + k as u64));
                for _ in 0..400 {
                    s.step();
                }
                fnv(&s.x)
            })
            .collect();
        let want: Vec<u64> = vec![5299582692352847507, 7089214374509910519, 10957178757399381325, 10284877480328031151, 17341071756613379604, 13592577301410766857, 15355611397475382062, 18163265238500246822, 5020999131014680316, 10522530267962144399, 15265985333790148770, 16565385814311348291];
        assert_eq!(got, want);
    }

    fn lab_model(w: [f64; 3], lab: Lab) -> V5 {
        V5 { w, weighted_births: true, plain_pincer: true, v7: true, lab: Some(lab), ..Default::default() }
    }

    /// The lab presets reproduce the fixed variants exactly.
    #[test]
    fn lab_presets_match() {
        for (k, w) in [[0.25, 0.5, 0.25], [0.4, 0.1, 0.5], [0.5, 0.2, 0.3]].into_iter().enumerate() {
            for (lab, fixed) in [
                (Lab::V73, V5 { w, weighted_births: true, plain_pincer: true, v7: true, ..Default::default() }),
                (Lab::V74, V5 { w, weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() }),
            ] {
                let mut a = V5Sim::new(&lab_model(w, lab), 0.62, 48, key_of(70 + k as u64));
                let mut b = V5Sim::new(&fixed, 0.62, 48, key_of(70 + k as u64));
                for _ in 0..300 {
                    assert_eq!(a.step(), b.step());
                }
                assert!(a.x == b.x, "{lab:?} at {w:?}");
            }
        }
        assert_eq!(Lab::parse("011,001,010,010").unwrap(), Lab::V74);
        assert_eq!(Lab::parse(&Lab::V73.tag()).unwrap(), Lab::V73);
    }

    /// sigma: A -> B -> C -> A, G -> P -> O -> G (FRESH bit dropped: the lab uses the plain pincer)
    fn sigma(x: &[u8]) -> Vec<u8> {
        const S: [u8; 7] = [EMPTY, B, C, A, G, O, P];
        x.iter().map(|&v| S[(v & 7) as usize]).collect()
    }

    /// Exact rotation covariance: running sigma(g) with weights (w_C, w_A, w_B) and the switch table shifted one
    /// column gives sigma of the run from g, cell for cell, for any switch pattern (weights off the vote lines).
    #[test]
    fn lab_rotation_exact() {
        let core = Lab::CORE;
        let one = |f: fn(&mut Lab)| {
            let mut l = core;
            f(&mut l);
            l
        };
        let patterns = [
            core,
            Lab::V73,
            Lab::V74,
            one(|l| l.parent[0] = false),
            one(|l| l.pincer[2] = true),
            one(|l| l.liquid[1] = true),
            one(|l| l.cannibal[1] = true),
            Lab { parent: [false; 3], pincer: [true; 3], liquid: [true; 3], cannibal: [true; 3] },
            Lab { parent: [true, false, true], pincer: [true, false, false], liquid: [false, false, true], cannibal: [true, false, true] },
        ];
        let ws = [[0.47, 0.31, 0.22], [0.29, 0.52, 0.19], [0.21, 0.36, 0.43]];
        let l = 32;
        for (pi, lab) in patterns.iter().enumerate() {
            for (wi, w) in ws.iter().enumerate() {
                let key = key_of(900 + (pi * 10 + wi) as u64);
                let m1 = lab_model(*w, *lab);
                let m2 = lab_model([w[2], w[0], w[1]], lab.rotated());
                let mut a = V5Sim::new(&m1, 0.7, l, key);
                let mut b = V5Sim::new(&m2, 0.7, l, key);
                b.x = sigma(&a.x);
                let mut changed = 0u64;
                for _ in 0..300 {
                    let ca = a.step();
                    let cb = b.step();
                    assert_eq!(ca[0], cb[0], "unstable count, pattern {pi} w {w:?}");
                    changed += ca[7];
                }
                assert!(sigma(&a.x) == b.x, "rotation fails for pattern {pi} ({}) at w {w:?}", lab.tag());
                assert!(changed > 0);
                // the test has teeth: an asymmetric table that is not rotated breaks it
                if !lab.is_symmetric() {
                    let mut c = V5Sim::new(&lab_model([w[2], w[0], w[1]], *lab), 0.7, l, key);
                    let mut a2 = V5Sim::new(&m1, 0.7, l, key);
                    c.x = sigma(&a2.x);
                    for _ in 0..300 {
                        a2.step();
                        c.step();
                    }
                    assert!(sigma(&a2.x) != c.x, "unrotated table should differ, pattern {pi} w {w:?}");
                }
            }
        }
    }

    #[test]
    fn gpu_matches_cpu() {
        let Ok(gpu) = Gpu::new() else {
            eprintln!("no GPU; skipped");
            return;
        };
        let l = 64;
        let cases: Vec<(V5, f64)> = vec![
            (V5::default(), 0.65),
            (V5::default(), 1.0),
            (V5 { w: [0.6, 0.3, 0.1], ..Default::default() }, 0.8),
            (V5 { w: [0.1, 0.5, 0.4], ..Default::default() }, 0.5),
            (V5 { w: [0.0, 0.5, 0.5], ..Default::default() }, 0.9),
            (V5 { w: [0.2, 0.2, 0.6], lo: 2, hi: 3, kill: 1, density: 0.6, weighted_births: false, plain_pincer: false, v7: false, green_no_vote: false, lab: None, attack_p: None, det_pick: false }, 0.7),
            (V5 { w: [1.0 / 3.0; 3], weighted_births: true, plain_pincer: true, ..Default::default() }, 0.59),
            (V5 { w: [0.2, 0.3, 0.5], weighted_births: true, plain_pincer: true, ..Default::default() }, 0.8),
            (V5 { w: [0.5, 0.25, 0.25], weighted_births: true, plain_pincer: true, ..Default::default() }, 1.0),
            (V5 { w: [1.0 / 3.0; 3], weighted_births: true, plain_pincer: true, v7: true, ..Default::default() }, 0.6),
            (V5 { w: [0.1, 0.6, 0.3], weighted_births: true, plain_pincer: true, v7: true, ..Default::default() }, 0.55),
            (V5 { w: [0.0, 1.0, 0.0], weighted_births: true, plain_pincer: true, v7: true, ..Default::default() }, 0.65),
            (V5 { w: [0.2, 0.45, 0.35], weighted_births: true, plain_pincer: true, v7: true, ..Default::default() }, 1.0),
            (V5 { w: [0.125, 0.175, 0.7], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, attack_p: Some([1.0; 3]), det_pick: true, ..Default::default() }, 1.0),
            (V5 { w: [1.0 / 3.0; 3], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, det_pick: true, ..Default::default() }, 0.8),
            (V5 { w: [1.0 / 3.0; 3], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() }, 0.6),
            (V5 { w: [0.5, 0.2, 0.3], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() }, 0.65),
            (V5 { w: [0.0, 0.5, 0.5], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() }, 0.7),
            (V5 { w: [0.25, 0.55, 0.2], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() }, 1.0),
            (lab_model([0.47, 0.31, 0.22], Lab::CORE), 0.65),
            (lab_model([0.2, 0.5, 0.3], Lab { parent: [false; 3], pincer: [true; 3], liquid: [true; 3], cannibal: [true; 3] }), 0.6),
            (lab_model([0.6, 0.15, 0.25], Lab { parent: [true, false, true], pincer: [true, false, false], liquid: [false, false, true], cannibal: [true, false, true] }), 0.7),
            (lab_model([0.1, 0.2, 0.7], Lab { parent: [true, true, false], pincer: [false, true, false], liquid: [true, false, true], cannibal: [false, false, true] }), 1.0),
            (V5 { w: [0.6, 0.2, 0.2], weighted_births: true, ..Default::default() }, 0.65),
            (V5 { w: [0.5, 0.25, 0.25], weighted_births: true, ..Default::default() }, 0.9),
            (V5 { w: [0.0, 0.5, 0.5], weighted_births: true, ..Default::default() }, 1.0),
            (V5 { w: [1.0, 0.0, 0.0], weighted_births: true, ..Default::default() }, 0.8),
        ];
        let mut sims: Vec<V5Sim> = cases.iter().enumerate().map(|(k, (m, a))| V5Sim::new(m, *a, l, key_of(1000 + k as u64))).collect();
        let reps: Vec<RepV5> = sims.iter().map(|s| RepV5::new(&s.th, s.key)).collect();
        let cells: Vec<u8> = sims.iter().flat_map(|s| s.x.clone()).collect();
        let mut g = V5Gpu::new(&gpu, l, reps, &cells);
        for _blk in 0..6 {
            let gc = g.step_block(50);
            for j in 0..50 {
                for (i, s) in sims.iter_mut().enumerate() {
                    let c = s.step();
                    assert_eq!(gc[j][i], c, "counts rep {i} step {}", s.t - 1);
                }
            }
            let all = g.read_all();
            for (i, s) in sims.iter().enumerate() {
                assert!(all[i * l * l..(i + 1) * l * l] == s.x[..], "state rep {i} t {}", s.t);
            }
        }
        // products must actually occur in the default case
        let c = sims[0].step();
        assert!(c[4] + c[5] + c[6] > 0, "no products: {c:?}");
    }
}

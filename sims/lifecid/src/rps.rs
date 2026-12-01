//! Coordination-order rock-paper-scissors on a Life body, version 2
//! (async_cid_code/explore/RULES_coordination_rps.txt, rps2.py, TriLife main.js variant 2).
//!
//! States 0 empty, 1 A, 2 B, 3 C, plus the FRESH_C flag (the cell became C in the last step).
//! Proposal of a cell, from the state at the start of the step:
//!   Life body (species-blind B3/S23): empty with n = 3 is born, species drawn from (wA, wB, wC);
//!   live with n in {2, 3} keeps its species; otherwise empty.
//!   Attacks override the body: B with nA >= 3 -> A;  C with nB >= 3 -> empty;
//!   A with a pincer (both opposite neighbours on one of the 4 axes FRESH_C) -> C.
//! Each cell takes its proposal with probability alpha; FRESH_C' = (new == C) & (old != C).
//!
//! Bit-sliced: planes A, B, C, F of 64 cells per u64. Random bits (Philox, same streams on GPU):
//!   stream 0 update mask (alpha), stream 1 "newborn is A" (wA), stream 2 "newborn is B, given
//!   not A" (wB / (wB + wC)). Initial state: stream 0 live (1 - p0), 1 A | live, 2 B | live & !A.

use crate::philox::{bmask, key_of, threshold, T_INIT};
use rayon::prelude::*;

pub const POINTS: &[(&str, [f64; 3])] = &[
    ("A", [1.0, 0.0, 0.0]),
    ("B", [0.0, 1.0, 0.0]),
    ("C", [0.0, 0.0, 1.0]),
    ("M_AB", [0.5, 0.5, 0.0]),
    ("M_BC", [0.0, 0.5, 0.5]),
    ("M_CA", [0.5, 0.0, 0.5]),
    ("O", [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]),
];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rps2 {
    pub w: [f64; 3],
    pub init: [f64; 4], // empty, A, B, C
    /// rule version: 2 = newborn species drawn from w, attacks always succeed;
    /// 3 = newborn inherits its parents' majority species (1-1-1 tie: uniform), attack X succeeds with
    ///     probability w_X / max(w) (explore/rps3.py, TriLife main.js variant v3)
    pub variant: u8,
    /// v2 rule modifications (bit flags, 0 = v2 as specified):
    ///   MOD_LOOSE: C's pincer needs one fresh C opposite any C (TriLife v4 loose pincer)
    ///   MOD_B2:    B's attack on C needs only 2 B neighbours (instead of 3)
    ///   MOD_BC:    B converts C into B instead of killing it
    pub mods: u8,
}

pub const MOD_LOOSE: u8 = 1;
pub const MOD_B2: u8 = 2;
pub const MOD_BC: u8 = 4;
/// newborns inherit their parents' majority species (1-1-1 tie uniform) instead of drawing it from w;
/// with this flag w only sets the initial composition (see main.rs --init-from-w)
pub const MOD_INHERIT: u8 = 8;

pub fn mods_suffix(m: u8) -> String {
    let mut s = String::new();
    if m & MOD_LOOSE != 0 {
        s += "+lp";
    }
    if m & MOD_B2 != 0 {
        s += "+b2";
    }
    if m & MOD_BC != 0 {
        s += "+bc";
    }
    if m & MOD_INHERIT != 0 {
        s += "+inh";
    }
    s
}

/// Thresholds used by the step: (alpha), (wA), (wB / (wB + wC)).
#[derive(Clone, Copy)]
pub struct RpsTh {
    pub alpha: (u32, bool),
    pub wa: (u32, bool),
    pub wb: (u32, bool),
    /// v3: attack success probabilities (A converts B, B kills C, C pincers A) and tie thresholds
    pub v3: bool,
    pub mods: u8,
    pub pa: (u32, bool),
    pub pb: (u32, bool),
    pub pc: (u32, bool),
}

/// v3 tie-break thresholds: first "A" with 1/3, then "B" with 1/2 of the rest.
pub const TIE3: (u32, bool) = (1431655765, false); // round(2^32 / 3)
pub const TIE2: (u32, bool) = (2147483648, false); // 2^31

impl Rps2 {
    pub fn thresholds(&self, alpha: f64) -> RpsTh {
        let s = self.w[1] + self.w[2];
        let m = self.w[0].max(self.w[1]).max(self.w[2]);
        let pr = |x: f64| if m > 0.0 { threshold(x / m) } else { (0, false) };
        RpsTh {
            alpha: threshold(alpha),
            wa: threshold(self.w[0]),
            wb: if s > 0.0 { threshold(self.w[1] / s) } else { (0, false) },
            v3: self.variant == 3,
            mods: self.mods,
            pa: pr(self.w[0]),
            pb: pr(self.w[1]),
            pc: pr(self.w[2]),
        }
    }
    pub fn label(&self) -> String {
        format!("RPS{}{}[{:.6},{:.6},{:.6}]", self.variant, mods_suffix(self.mods), self.w[0], self.w[1], self.w[2])
    }
    pub fn id(&self) -> u64 {
        let th = self.thresholds(0.5);
        let v2 = 0x5250_5332_0000_0000 ^ (th.wa.0 as u64) << 1 ^ (th.wb.0 as u64) << 31 ^ th.wa.1 as u64 ^ (th.wb.1 as u64) << 63;
        let base = if self.variant == 3 { crate::philox::splitmix64(v2 ^ 0x5250_5333) } else { v2 };
        if self.mods != 0 { crate::philox::splitmix64(base ^ 0x4D4F_4400 ^ self.mods as u64) } else { base }
    }
}

#[derive(Clone)]
pub struct RpsGrid {
    pub l: usize,
    pub w: usize,
    pub a: Vec<u64>,
    pub b: Vec<u64>,
    pub c: Vec<u64>,
    pub f: Vec<u64>,
}

#[inline(always)]
fn m64(th: (u32, bool), key: [u32; 2], i: usize, r: usize, t: u32, stream: u32, need: u64) -> u64 {
    // two 32-cell halves; a half's stream is drawn only if a cell in it needs it
    let lo = if need as u32 != 0 { bmask(th, key, 2 * i as u32, r as u32, t, stream) as u64 } else { 0 };
    let hi = if (need >> 32) as u32 != 0 { bmask(th, key, 2 * i as u32 + 1, r as u32, t, stream) as u64 } else { 0 };
    lo | hi << 32
}

impl RpsGrid {
    pub fn empty(l: usize) -> RpsGrid {
        assert!(l % 64 == 0 && l >= 64, "CPU engine needs L to be a multiple of 64");
        let n = l * l / 64;
        RpsGrid { l, w: l / 64, a: vec![0; n], b: vec![0; n], c: vec![0; n], f: vec![0; n] }
    }

    pub fn random(l: usize, init: [f64; 4], seed: u64) -> RpsGrid {
        let mut g = RpsGrid::empty(l);
        let key = key_of(seed);
        let live = threshold(1.0 - init[0]);
        let s = init[1] + init[2] + init[3];
        let ta = if s > 0.0 { threshold(init[1] / s) } else { (0, false) };
        let tb = if init[2] + init[3] > 0.0 { threshold(init[2] / (init[2] + init[3])) } else { (0, false) };
        let w = g.w;
        let rows: Vec<(Vec<u64>, Vec<u64>, Vec<u64>)> = (0..l)
            .into_par_iter()
            .map(|r| {
                let (mut a, mut b, mut c) = (vec![0u64; w], vec![0u64; w], vec![0u64; w]);
                for i in 0..w {
                    let lv = m64(live, key, i, r, T_INIT, 0, !0);
                    let ia = m64(ta, key, i, r, T_INIT, 1, lv);
                    let ib = m64(tb, key, i, r, T_INIT, 2, lv & !ia);
                    a[i] = lv & ia;
                    b[i] = lv & !ia & ib;
                    c[i] = lv & !ia & !ib;
                }
                (a, b, c)
            })
            .collect();
        for (r, (a, b, c)) in rows.into_iter().enumerate() {
            g.a[r * w..(r + 1) * w].copy_from_slice(&a);
            g.b[r * w..(r + 1) * w].copy_from_slice(&b);
            g.c[r * w..(r + 1) * w].copy_from_slice(&c);
        }
        g
    }

    /// Row-major bytes 0..3.
    pub fn to_bytes(&self) -> Vec<u8> {
        let l = self.l;
        let mut out = vec![0u8; l * l];
        for r in 0..l {
            for c in 0..l {
                let (i, j) = (r * self.w + c / 64, c % 64);
                out[r * l + c] = ((self.a[i] >> j & 1) + 2 * (self.b[i] >> j & 1) + 3 * (self.c[i] >> j & 1)) as u8;
            }
        }
        out
    }

    pub fn counts(&self) -> [u64; 3] {
        let pc = |v: &Vec<u64>| v.iter().map(|x| x.count_ones() as u64).sum::<u64>();
        [pc(&self.a), pc(&self.b), pc(&self.c)]
    }

    /// Interleaved u32 words [row][word32][plane A, B, C, F] (GPU layout).
    pub fn to_u32_words(&self) -> Vec<u32> {
        let mut v = Vec::with_capacity(self.a.len() * 8);
        for i in 0..self.a.len() {
            for half in 0..2 {
                for p in [&self.a, &self.b, &self.c, &self.f] {
                    v.push((p[i] >> (32 * half)) as u32);
                }
            }
        }
        v
    }

    pub fn from_u32_words(l: usize, w: &[u32]) -> RpsGrid {
        let mut g = RpsGrid::empty(l);
        for i in 0..g.a.len() {
            let get = |half: usize, p: usize| w[(2 * i + half) * 4 + p] as u64;
            g.a[i] = get(0, 0) | get(1, 0) << 32;
            g.b[i] = get(0, 1) | get(1, 1) << 32;
            g.c[i] = get(0, 2) | get(1, 2) << 32;
            g.f[i] = get(0, 3) | get(1, 3) << 32;
        }
        g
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

struct Nb<'a> {
    up: &'a [u64],
    mid: &'a [u64],
    dn: &'a [u64],
}
impl Nb<'_> {
    #[inline(always)]
    fn w_(&self, row: &[u64], i: usize) -> u64 {
        let w = row.len();
        (row[i] << 1) | (row[if i == 0 { w - 1 } else { i - 1 }] >> 63)
    }
    #[inline(always)]
    fn e_(&self, row: &[u64], i: usize) -> u64 {
        let w = row.len();
        (row[i] >> 1) | (row[if i + 1 == w { 0 } else { i + 1 }] << 63)
    }
    /// 8 neighbour words: N, S, W, E, NW, SE, NE, SW
    #[inline(always)]
    fn eight(&self, i: usize) -> [u64; 8] {
        [
            self.up[i],
            self.dn[i],
            self.w_(self.mid, i),
            self.e_(self.mid, i),
            self.w_(self.up, i),
            self.e_(self.dn, i),
            self.e_(self.up, i),
            self.w_(self.dn, i),
        ]
    }
}

pub struct WordEval {
    pub born: u64,
    /// majority of the three parents of a newborn (inherited births): A, B, C, or a 1-1-1 tie
    pub maj_a: u64,
    pub maj_b: u64,
    pub maj_c: u64,
    pub tie: u64,
    /// deterministic proposals (births excluded)
    pub da: u64,
    pub db: u64,
    pub dc: u64,
    pub unstable: u64,
}

/// Rule evaluation for word i of a row, given the row slices of the four planes (v2 as specified).
#[inline(always)]
pub fn eval(
    a: (&[u64], &[u64], &[u64]),
    b: (&[u64], &[u64], &[u64]),
    c: (&[u64], &[u64], &[u64]),
    f: (&[u64], &[u64], &[u64]),
    i: usize,
) -> WordEval {
    eval_m(a, b, c, f, i, 0)
}

/// v2 rule evaluation with modifications `mods` (MOD_LOOSE, MOD_B2, MOD_BC).
#[inline(always)]
pub fn eval_m(
    a: (&[u64], &[u64], &[u64]),
    b: (&[u64], &[u64], &[u64]),
    c: (&[u64], &[u64], &[u64]),
    f: (&[u64], &[u64], &[u64]),
    i: usize,
    mods: u8,
) -> WordEval {
    let na = Nb { up: a.0, mid: a.1, dn: a.2 }.eight(i);
    let nbv = Nb { up: b.0, mid: b.1, dn: b.2 }.eight(i);
    let nc = Nb { up: c.0, mid: c.1, dn: c.2 }.eight(i);
    let nf = Nb { up: f.0, mid: f.1, dn: f.2 }.eight(i);
    let (mut sn, mut sa, mut sb) = ([0u64; 4], [0u64; 4], [0u64; 4]);
    for k in 0..8 {
        add(&mut sn, na[k] | nbv[k] | nc[k]);
        add(&mut sa, na[k]);
        add(&mut sb, nbv[k]);
    }
    let n2 = !sn[3] & !sn[2] & sn[1] & !sn[0];
    let n3 = !sn[3] & !sn[2] & sn[1] & sn[0];
    let ga = sa[3] | sa[2] | (sa[1] & sa[0]); // nA >= 3
    let gb = if mods & MOD_B2 != 0 { sb[3] | sb[2] | sb[1] } else { sb[3] | sb[2] | (sb[1] & sb[0]) }; // nB >= 2 or 3
    let p = if mods & MOD_LOOSE != 0 {
        // one opposite neighbour just became C, the other is any C (fresh C cells are C)
        (nf[0] & nc[1]) | (nf[1] & nc[0]) | (nf[2] & nc[3]) | (nf[3] & nc[2]) | (nf[4] & nc[5]) | (nf[5] & nc[4]) | (nf[6] & nc[7]) | (nf[7] & nc[6])
    } else {
        (nf[0] & nf[1]) | (nf[2] & nf[3]) | (nf[4] & nf[5]) | (nf[6] & nf[7])
    };
    let (xa, xb, xc) = (a.1[i], b.1[i], c.1[i]);
    let live = xa | xb | xc;
    let s = n2 | n3;
    let born = !live & n3;
    let da = (xa & s & !p) | (xb & ga);
    let db = (xb & s & !ga) | if mods & MOD_BC != 0 { xc & gb } else { 0 };
    let dc = (xc & s & !gb) | (xa & p);
    let unstable = born | (da ^ xa) | (db ^ xb) | (dc ^ xc);
    let ga2 = sa[3] | sa[2] | sa[1];
    let gb2 = sb[3] | sb[2] | sb[1];
    let rest = born & !ga2 & !gb2;
    let tie = rest & (!sa[3] & !sa[2] & !sa[1] & sa[0]) & (!sb[3] & !sb[2] & !sb[1] & sb[0]);
    WordEval { born, maj_a: born & ga2, maj_b: born & !ga2 & gb2, maj_c: rest & !tie, tie, da, db, dc, unstable }
}

#[inline(always)]
pub(crate) fn tri(v: &[u64], ru: usize, r: usize, rd: usize, w: usize) -> (&[u64], &[u64], &[u64]) {
    (&v[ru * w..(ru + 1) * w], &v[r * w..(r + 1) * w], &v[rd * w..(rd + 1) * w])
}

/// v3 pieces of the rule for word i (state at the start of the step).
pub struct V3Eval {
    pub xa: u64,
    pub xb: u64,
    pub xc: u64,
    pub s: u64,       // live with n in {2, 3}: Life keeps the cell
    pub born_a: u64,  // empty, n = 3, majority A (>= 2 A parents)
    pub born_b: u64,
    pub born_c: u64,
    pub tie: u64,     // empty, n = 3, one parent of each species
    pub att_b: u64,   // B with >= 3 A neighbours (A converts B with prob pA)
    pub att_c: u64,   // C with >= 3 B neighbours (B kills C with prob pB)
    pub att_a: u64,   // A in a strict pincer of fresh C (C converts A with prob pC)
    pub possible: u64, // cells that change with non-zero probability when updated
}

#[inline(always)]
pub fn eval_v3(
    a: (&[u64], &[u64], &[u64]),
    b: (&[u64], &[u64], &[u64]),
    c: (&[u64], &[u64], &[u64]),
    f: (&[u64], &[u64], &[u64]),
    i: usize,
    th: &RpsTh,
) -> V3Eval {
    let na = Nb { up: a.0, mid: a.1, dn: a.2 }.eight(i);
    let nbv = Nb { up: b.0, mid: b.1, dn: b.2 }.eight(i);
    let nc = Nb { up: c.0, mid: c.1, dn: c.2 }.eight(i);
    let nf = Nb { up: f.0, mid: f.1, dn: f.2 }.eight(i);
    let (mut sn, mut sa, mut sb) = ([0u64; 4], [0u64; 4], [0u64; 4]);
    for k in 0..8 {
        add(&mut sn, na[k] | nbv[k] | nc[k]);
        add(&mut sa, na[k]);
        add(&mut sb, nbv[k]);
    }
    let n2 = !sn[3] & !sn[2] & sn[1] & !sn[0];
    let n3 = !sn[3] & !sn[2] & sn[1] & sn[0];
    let ga3 = sa[3] | sa[2] | (sa[1] & sa[0]);
    let gb3 = sb[3] | sb[2] | (sb[1] & sb[0]);
    let ga2 = sa[3] | sa[2] | sa[1];
    let gb2 = sb[3] | sb[2] | sb[1];
    let eqa1 = !sa[3] & !sa[2] & !sa[1] & sa[0];
    let eqb1 = !sb[3] & !sb[2] & !sb[1] & sb[0];
    let p = (nf[0] & nf[1]) | (nf[2] & nf[3]) | (nf[4] & nf[5]) | (nf[6] & nf[7]);
    let (xa, xb, xc) = (a.1[i], b.1[i], c.1[i]);
    let live = xa | xb | xc;
    let s = n2 | n3;
    let born = !live & n3;
    let rest = born & !ga2 & !gb2;
    let tie = rest & eqa1 & eqb1;
    let on = |t: (u32, bool)| if t.1 || t.0 > 0 { !0u64 } else { 0 };
    let att_b = xb & ga3 & on(th.pa);
    let att_c = xc & gb3 & on(th.pb);
    let att_a = xa & p & on(th.pc);
    let possible = born | (live & !s) | att_a | att_b | att_c;
    V3Eval { xa, xb, xc, s, born_a: born & ga2, born_b: born & !ga2 & gb2, born_c: rest & !tie, tie, att_b, att_c, att_a, possible }
}

/// v3 proposal applied with update mask m (random bits drawn per word as on the GPU).
#[inline(always)]
pub fn apply_v3(e: &V3Eval, th: &RpsTh, key: [u32; 2], i: usize, r: usize, t: u32) -> [u64; 4] {
    let m = m64(th.alpha, key, i, r, t, 0, e.possible);
    let tie_m = e.tie & m;
    let ta = m64(TIE3, key, i, r, t, 1, tie_m);
    let tb = m64(TIE2, key, i, r, t, 2, tie_m & !ta);
    let ma = m64(th.pa, key, i, r, t, 3, e.att_b & m);
    let mb = m64(th.pb, key, i, r, t, 4, e.att_c & m);
    let mc = m64(th.pc, key, i, r, t, 5, e.att_a & m);
    let conv_b = e.att_b & ma;
    let kill_c = e.att_c & mb;
    let conv_a = e.att_a & mc;
    let pa = (e.xa & e.s & !conv_a) | conv_b | e.born_a | (e.tie & ta);
    let pb = (e.xb & e.s & !conv_b) | e.born_b | (e.tie & !ta & tb);
    let pc = (e.xc & e.s & !kill_c) | conv_a | e.born_c | (e.tie & !ta & !tb);
    let na = (e.xa & !m) | (pa & m);
    let nb = (e.xb & !m) | (pb & m);
    let nc = (e.xc & !m) | (pc & m);
    [na, nb, nc, nc & !e.xc]
}

/// One step; returns [unstable, A, B, C] counts of the state before the step.
pub fn step(src: &RpsGrid, dst: &mut RpsGrid, th: &RpsTh, seed: u64, t: u32) -> [u64; 4] {
    let key = key_of(seed);
    let (l, w) = (src.l, src.w);
    let rows: Vec<([u64; 4], Vec<[u64; 4]>)> = (0..l)
        .into_par_iter()
        .map(|r| {
            let ru = (r + l - 1) % l;
            let rd = (r + 1) % l;
            let (pa, pb, pc, pf) = (tri(&src.a, ru, r, rd, w), tri(&src.b, ru, r, rd, w), tri(&src.c, ru, r, rd, w), tri(&src.f, ru, r, rd, w));
            let mut cnt = [0u64; 4];
            let mut out = Vec::with_capacity(w);
            for i in 0..w {
                let (xa, xb, xc) = (pa.1[i], pb.1[i], pc.1[i]);
                cnt[1] += xa.count_ones() as u64;
                cnt[2] += xb.count_ones() as u64;
                cnt[3] += xc.count_ones() as u64;
                if th.v3 {
                    let e = eval_v3(pa, pb, pc, pf, i, th);
                    if e.possible == 0 {
                        out.push([xa, xb, xc, 0]);
                        continue;
                    }
                    cnt[0] += e.possible.count_ones() as u64;
                    out.push(apply_v3(&e, th, key, i, r, t));
                    continue;
                }
                let e = eval_m(pa, pb, pc, pf, i, th.mods);
                if e.unstable == 0 {
                    out.push([xa, xb, xc, 0]);
                    continue;
                }
                cnt[0] += e.unstable.count_ones() as u64;
                let m = m64(th.alpha, key, i, r, t, 0, e.unstable);
                let bm = e.born & m;
                let (pa_, pb_, pc_) = if th.mods & MOD_INHERIT != 0 {
                    let tm = e.tie & m;
                    let ta = m64(TIE3, key, i, r, t, 1, tm);
                    let tb = m64(TIE2, key, i, r, t, 2, tm & !ta);
                    (e.da | e.maj_a | (tm & ta), e.db | e.maj_b | (tm & !ta & tb), e.dc | e.maj_c | (tm & !ta & !tb))
                } else {
                    let ma = m64(th.wa, key, i, r, t, 1, bm);
                    let mb = m64(th.wb, key, i, r, t, 2, bm & !ma);
                    (e.da | (bm & ma), e.db | (bm & !ma & mb), e.dc | (bm & !ma & !mb))
                };
                let na = (xa & !m) | (pa_ & m);
                let nb = (xb & !m) | (pb_ & m);
                let nc = (xc & !m) | (pc_ & m);
                out.push([na, nb, nc, nc & !xc]);
            }
            (cnt, out)
        })
        .collect();
    let mut tot = [0u64; 4];
    for (r, (cnt, out)) in rows.into_iter().enumerate() {
        for k in 0..4 {
            tot[k] += cnt[k];
        }
        for (i, v) in out.into_iter().enumerate() {
            dst.a[r * w + i] = v[0];
            dst.b[r * w + i] = v[1];
            dst.c[r * w + i] = v[2];
            dst.f[r * w + i] = v[3];
        }
    }
    tot
}

/// Unstable-cell count of a configuration (uses its FRESH_C plane): v2 rule.
pub fn unstable_count(g: &RpsGrid) -> u64 {
    let (l, w) = (g.l, g.w);
    (0..l)
        .into_par_iter()
        .map(|r| {
            let ru = (r + l - 1) % l;
            let rd = (r + 1) % l;
            (0..w)
                .map(|i| eval(tri(&g.a, ru, r, rd, w), tri(&g.b, ru, r, rd, w), tri(&g.c, ru, r, rd, w), tri(&g.f, ru, r, rd, w), i).unstable.count_ones() as u64)
                .sum::<u64>()
        })
        .sum()
}

/// Cells that can change when updated, for either rule version.
pub fn unstable_count_model(g: &RpsGrid, m: &Rps2) -> u64 {
    if m.variant != 3 {
        if m.mods == 0 {
            return unstable_count(g);
        }
        let (l, w) = (g.l, g.w);
        return (0..l)
            .into_par_iter()
            .map(|r| {
                let ru = (r + l - 1) % l;
                let rd = (r + 1) % l;
                (0..w)
                    .map(|i| eval_m(tri(&g.a, ru, r, rd, w), tri(&g.b, ru, r, rd, w), tri(&g.c, ru, r, rd, w), tri(&g.f, ru, r, rd, w), i, m.mods).unstable.count_ones() as u64)
                    .sum::<u64>()
            })
            .sum();
    }
    let th = m.thresholds(0.5);
    let (l, w) = (g.l, g.w);
    (0..l)
        .into_par_iter()
        .map(|r| {
            let ru = (r + l - 1) % l;
            let rd = (r + 1) % l;
            (0..w)
                .map(|i| eval_v3(tri(&g.a, ru, r, rd, w), tri(&g.b, ru, r, rd, w), tri(&g.c, ru, r, rd, w), tri(&g.f, ru, r, rd, w), i, &th).possible.count_ones() as u64)
                .sum::<u64>()
        })
        .sum()
}

pub struct RpsSim {
    pub model: Rps2,
    pub th: RpsTh,
    pub seed: u64,
    pub t: u32,
    pub cur: RpsGrid,
    nxt: RpsGrid,
}

impl RpsSim {
    pub fn new(model: Rps2, alpha: f64, l: usize, seed: u64) -> RpsSim {
        let cur = RpsGrid::random(l, model.init, seed);
        RpsSim { model, th: model.thresholds(alpha), seed, t: 0, nxt: RpsGrid::empty(l), cur }
    }
    pub fn step(&mut self) -> [u64; 4] {
        let c = step(&self.cur, &mut self.nxt, &self.th, self.seed, self.t);
        std::mem::swap(&mut self.cur, &mut self.nxt);
        self.t += 1;
        c
    }
}

/// Points along a path of waypoints, equally spaced in arc length (barycentric coordinates).
/// Waypoints: names from [`POINTS`] or "(a,b,c)" (normalised to sum 1), joined by '>'.
pub fn parse_path(s: &str, n: usize) -> Result<Vec<[f64; 3]>, String> {
    let mut wps: Vec<[f64; 3]> = vec![];
    for tok in s.split('>').map(str::trim) {
        if let Some((_, w)) = POINTS.iter().find(|(nm, _)| nm.eq_ignore_ascii_case(tok)) {
            wps.push(*w);
            continue;
        }
        let inner = tok.trim_start_matches('(').trim_end_matches(')');
        let v: Vec<f64> = inner.split(',').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| format!("bad waypoint '{tok}'"))?;
        if v.len() != 3 || v.iter().any(|&x| x < 0.0) || v.iter().sum::<f64>() <= 0.0 {
            return Err(format!("bad waypoint '{tok}' (need three non-negative weights)"));
        }
        let s: f64 = v.iter().sum();
        wps.push([v[0] / s, v[1] / s, v[2] / s]);
    }
    if wps.len() == 1 || n <= 1 {
        return Ok(vec![wps[0]]);
    }
    let seg: Vec<f64> = wps.windows(2).map(|p| (0..3).map(|k| (p[1][k] - p[0][k]).powi(2)).sum::<f64>().sqrt()).collect();
    let total: f64 = seg.iter().sum();
    let mut out = vec![];
    for j in 0..n {
        let mut d = total * j as f64 / (n - 1) as f64;
        let mut k = 0;
        while k + 1 < seg.len() && d > seg[k] {
            d -= seg[k];
            k += 1;
        }
        let f = if seg[k] > 0.0 { (d / seg[k]).min(1.0) } else { 0.0 };
        let p: [f64; 3] = std::array::from_fn(|q| wps[k][q] + f * (wps[k + 1][q] - wps[k][q]));
        out.push(p.map(|x| (x * 1e9).round() / 1e9));
    }
    Ok(out)
}

/// Regular triangle grid with n divisions (same order as explore/rps.py triangle()).
pub fn triangle(n: usize) -> Vec<[f64; 3]> {
    let mut v = vec![];
    for i in 0..=n {
        for j in 0..=n - i {
            v.push([i as f64 / n as f64, j as f64 / n as f64, (n - i - j) as f64 / n as f64]);
        }
    }
    v
}

/// Isolated 2x2 blocks: four live cells in a 2x2 square whose 12 surrounding cells (the Moore ring of
/// the square) are all empty; torus. Works on any symbol image (0 = empty; a binary image's blocks are
/// "pure A"). Returns 21 counters:
///   [0] total, [1..=3] pure A, B, C, [4] stable mixed, [5] unstable mixed,
///   [6..21] composition histogram indexed by (nA, nB) as block_comp_index (nC = 4 - nA - nB).
/// In RPS2 v2 every cell of an isolated block has exactly the other three as neighbours, so Life keeps it;
/// only 3A+1B (the B converts) and 3B+1C (the C is killed) change, and no pincer is possible.
pub fn count_isolated_blocks(x: &[u8], l: usize) -> [u64; 21] {
    let mut c = [0u64; 21];
    let at = |r: usize, k: usize| x[(r % l) * l + (k % l)];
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
            let na = cells.iter().filter(|&&v| v == 1).count();
            let nb = cells.iter().filter(|&&v| v == 2).count();
            let nc = cells.iter().filter(|&&v| v == 3).count();
            if na == 4 || nb == 4 || nc == 4 {
                c[1 + (na < 4) as usize + (na < 4 && nb < 4) as usize] += 1;
            } else if (na == 3 && nb == 1) || (nb == 3 && nc == 1) {
                c[5] += 1;
            } else {
                c[4] += 1;
            }
            c[6 + block_comp_index(na, nb)] += 1;
        }
    }
    c
}

/// Index 0..15 of a block composition (nA, nB), nC = 4 - nA - nB; order: nA = 4, 3, 2, 1, 0 and
/// within each nA, nB descending.
pub fn block_comp_index(na: usize, nb: usize) -> usize {
    let start = [10, 6, 3, 1, 0]; // first index for nA = 0..4 (nA = 4 -> 0)
    start[na] + (4 - na - nb)
}

pub const BLOCK_COMP_LABELS: [&str; 15] = [
    "AAAA", "AAAB", "AAAC", "AABB", "AABC", "AACC", "ABBB", "ABBC", "ABCC", "ACCC", "BBBB", "BBBC", "BBCC", "BCCC", "CCCC",
];

/// Names of the event counters returned by [`classify_events`].
pub const EVENT_NAMES: [&str; 20] = [
    "pop_empty", "pop_A", "pop_B", "pop_C",
    "birth_A", "birth_B", "birth_C",
    "death_A", "death_B", "death_C",
    "conv_BA", "rescue_BA", "pincer_AC", "kill_C",
    "elig_conv", "elig_conv_doomed", "doomed_B", "elig_kill", "elig_birth", "changed",
];

/// Classify every change between consecutive configurations x^t (prev) and x^{t+1} (next), using
/// the neighbourhoods of prev (torus). Within one step each change has exactly one cause:
///   empty -> X birth;  B -> A conversion (attack);  A -> C pincer;  C -> empty kill if prev had
///   nB >= 3, else Life death;  A, B -> empty Life death.
/// Also counts opportunities in prev: B cells with nA >= 3 (elig_conv), of which Life alone would kill
/// (n not 2 or 3: elig_conv_doomed), all such doomed B cells (doomed_B), C cells with nB >= 3 and empty
/// cells with exactly 3 live neighbours. rescue_BA = conversions of doomed B cells.
pub fn classify_events(prev: &[u8], next: &[u8], l: usize) -> [u64; 20] {
    let mut c = [0u64; 20];
    for r in 0..l {
        for col in 0..l {
            let k = r * l + col;
            let (s, t) = (prev[k], next[k]);
            let (mut n, mut na, mut nb) = (0u32, 0u32, 0u32);
            for dr in [l - 1, 0, 1] {
                for dc in [l - 1, 0, 1] {
                    if dr == 0 && dc == 0 {
                        continue;
                    }
                    let v = prev[((r + dr) % l) * l + (col + dc) % l];
                    n += (v > 0) as u32;
                    na += (v == 1) as u32;
                    nb += (v == 2) as u32;
                }
            }
            c[s as usize] += 1;
            let doomed = n != 2 && n != 3;
            match s {
                0 if n == 3 => c[18] += 1,
                2 => {
                    if doomed {
                        c[16] += 1;
                    }
                    if na >= 3 {
                        c[14] += 1;
                        if doomed {
                            c[15] += 1;
                        }
                    }
                }
                3 if nb >= 3 => c[17] += 1,
                _ => {}
            }
            if s == t {
                continue;
            }
            c[19] += 1;
            match (s, t) {
                (0, x) => c[3 + x as usize] += 1,
                (2, 1) => {
                    c[10] += 1;
                    if doomed {
                        c[11] += 1;
                    }
                }
                (1, 3) => c[12] += 1,
                (3, 0) if nb >= 3 => c[13] += 1,
                (x, 0) => c[6 + x as usize] += 1,
                _ => {}
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cpu::CpuSim;
    use crate::philox::bmask;
    use crate::rule::Rule;

    /// Scalar reference straight from the spec, using the same random bits.
    fn reference_step(g: &RpsGrid, th: &RpsTh, seed: u64, t: u32) -> RpsGrid {
        reference_step_m(g, th, seed, t, 0)
    }

    /// v2 from the spec, cell by cell, with the rule modifications written out explicitly.
    fn reference_step_m(g: &RpsGrid, th: &RpsTh, seed: u64, t: u32, mods: u8) -> RpsGrid {
        let l = g.l;
        let x = g.to_bytes();
        let fr: Vec<u8> = (0..l * l).map(|k| (g.f[(k / l) * g.w + (k % l) / 64] >> (k % 64) & 1) as u8).collect();
        let key = key_of(seed);
        let bit = |th: (u32, bool), r: usize, c: usize, stream: u32| bmask(th, key, (c / 32) as u32, r as u32, t, stream) >> (c % 32) & 1 == 1;
        let at = |v: &Vec<u8>, r: isize, c: isize| v[((r + l as isize) as usize % l) * l + (c + l as isize) as usize % l];
        let mut out = RpsGrid::empty(l);
        for r in 0..l {
            for c in 0..l {
                let (ri, ci) = (r as isize, c as isize);
                let s = x[r * l + c];
                let mut n = 0;
                let mut na = 0;
                let mut nb = 0;
                for dr in -1..=1 {
                    for dc in -1..=1 {
                        if dr == 0 && dc == 0 {
                            continue;
                        }
                        let v = at(&x, ri + dr, ci + dc);
                        n += (v > 0) as u32;
                        na += (v == 1) as u32;
                        nb += (v == 2) as u32;
                    }
                }
                let loose = mods & MOD_LOOSE != 0;
                let pincer = [((-1, 0), (1, 0)), ((0, -1), (0, 1)), ((-1, -1), (1, 1)), ((-1, 1), (1, -1))].iter().any(|&((a1, b1), (a2, b2))| {
                    let (f1, f2) = (at(&fr, ri + a1, ci + b1) == 1, at(&fr, ri + a2, ci + b2) == 1);
                    let (c1, c2) = (at(&x, ri + a1, ci + b1) == 3, at(&x, ri + a2, ci + b2) == 3);
                    if loose { (f1 && c2) || (f2 && c1) } else { f1 && f2 }
                });
                let b_need = if mods & MOD_B2 != 0 { 2 } else { 3 };
                // proposal
                let mut p = if s == 0 {
                    if n == 3 {
                        if mods & MOD_INHERIT != 0 {
                            let nc = 3 - na - nb;
                            if na >= 2 { 1 } else if nb >= 2 { 2 } else if nc >= 2 { 3 }
                            else if bit(TIE3, r, c, 1) { 1 } else if bit(TIE2, r, c, 2) { 2 } else { 3 }
                        } else if bit(th.wa, r, c, 1) { 1 } else if bit(th.wb, r, c, 2) { 2 } else { 3 }
                    } else {
                        0
                    }
                } else if n == 2 || n == 3 {
                    s
                } else {
                    0
                };
                if s == 2 && na >= 3 {
                    p = 1;
                }
                if s == 3 && nb >= b_need {
                    p = if mods & MOD_BC != 0 { 2 } else { 0 };
                }
                if s == 1 && pincer {
                    p = 3;
                }
                let new = if p != s && bit(th.alpha, r, c, 0) { p } else { s };
                let (i, j) = (r * out.w + c / 64, c % 64);
                match new {
                    1 => out.a[i] |= 1 << j,
                    2 => out.b[i] |= 1 << j,
                    3 => out.c[i] |= 1 << j,
                    _ => {}
                }
                if new == 3 && s != 3 {
                    out.f[i] |= 1 << j;
                }
            }
        }
        out
    }

    #[test]
    fn bitsliced_matches_spec() {
        for &(w, alpha) in &[([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8), ([0.1, 0.45, 0.45], 1.0), ([0.0, 0.5, 0.5], 0.6), ([0.6, 0.0, 0.4], 0.9), ([0.2, 0.8, 0.0], 0.5)] {
            let model = Rps2 { w, init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods: 0 };
            let mut sim = RpsSim::new(model, alpha, 128, 77);
            for _ in 0..40 {
                let expect = reference_step(&sim.cur, &sim.th, sim.seed, sim.t);
                sim.step();
                assert_eq!(sim.cur.a, expect.a, "w={w:?} alpha={alpha} t={}", sim.t);
                assert_eq!(sim.cur.b, expect.b);
                assert_eq!(sim.cur.c, expect.c);
                assert_eq!(sim.cur.f, expect.f);
            }
        }
    }

    /// v3 cell by cell, following TriLife main.js step() for variant v3, with the same random bits.
    fn reference_step_v3(g: &RpsGrid, th: &RpsTh, seed: u64, t: u32) -> RpsGrid {
        let l = g.l;
        let x = g.to_bytes();
        let fr: Vec<u8> = (0..l * l).map(|k| (g.f[(k / l) * g.w + (k % l) / 64] >> (k % 64) & 1) as u8).collect();
        let key = key_of(seed);
        let bit = |th: (u32, bool), r: usize, c: usize, stream: u32| bmask(th, key, (c / 32) as u32, r as u32, t, stream) >> (c % 32) & 1 == 1;
        let at = |v: &Vec<u8>, r: isize, c: isize| v[((r + l as isize) as usize % l) * l + (c + l as isize) as usize % l];
        let mut out = RpsGrid::empty(l);
        for r in 0..l {
            for c in 0..l {
                let (ri, ci) = (r as isize, c as isize);
                let s = x[r * l + c];
                let mut cnt = [0u32; 4];
                for dr in -1..=1 {
                    for dc in -1..=1 {
                        if dr != 0 || dc != 0 {
                            cnt[at(&x, ri + dr, ci + dc) as usize] += 1;
                        }
                    }
                }
                let live = cnt[1] + cnt[2] + cnt[3];
                let pincer = [((-1, 0), (1, 0)), ((0, -1), (0, 1)), ((-1, -1), (1, 1)), ((-1, 1), (1, -1))]
                    .iter()
                    .any(|&((a1, b1), (a2, b2))| at(&fr, ri + a1, ci + b1) == 1 && at(&fr, ri + a2, ci + b2) == 1);
                let mut p = if s == 0 {
                    if live == 3 {
                        if cnt[1] >= 2 { 1 } else if cnt[2] >= 2 { 2 } else if cnt[3] >= 2 { 3 }
                        else if bit(TIE3, r, c, 1) { 1 } else if bit(TIE2, r, c, 2) { 2 } else { 3 }
                    } else {
                        0
                    }
                } else if live == 2 || live == 3 {
                    s
                } else {
                    0
                };
                if s == 2 && cnt[1] >= 3 && bit(th.pa, r, c, 3) {
                    p = 1;
                }
                if s == 3 && cnt[2] >= 3 && bit(th.pb, r, c, 4) {
                    p = 0;
                }
                if s == 1 && pincer && bit(th.pc, r, c, 5) {
                    p = 3;
                }
                let new = if bit(th.alpha, r, c, 0) { p } else { s };
                let (i, j) = (r * out.w + c / 64, c % 64);
                match new {
                    1 => out.a[i] |= 1 << j,
                    2 => out.b[i] |= 1 << j,
                    3 => out.c[i] |= 1 << j,
                    _ => {}
                }
                if new == 3 && s != 3 {
                    out.f[i] |= 1 << j;
                }
            }
        }
        out
    }

    #[test]
    fn v3_bitsliced_matches_app_rule() {
        for &(w, alpha) in &[([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8), ([0.1, 0.45, 0.45], 1.0), ([0.0, 0.5, 0.5], 0.6), ([0.6, 0.1, 0.3], 0.9), ([0.2, 0.8, 0.0], 0.5)] {
            let model = Rps2 { w, init: [0.4, 0.2, 0.2, 0.2], variant: 3, mods: 0 };
            let mut sim = RpsSim::new(model, alpha, 128, 91);
            let mut changed = 0;
            for _ in 0..40 {
                let expect = reference_step_v3(&sim.cur, &sim.th, sim.seed, sim.t);
                let before = sim.cur.clone();
                sim.step();
                assert_eq!(sim.cur.a, expect.a, "v3 w={w:?} alpha={alpha} t={}", sim.t);
                assert_eq!(sim.cur.b, expect.b);
                assert_eq!(sim.cur.c, expect.c);
                assert_eq!(sim.cur.f, expect.f);
                changed += before.a.iter().zip(&sim.cur.a).filter(|(p, q)| p != q).count();
            }
            assert!(changed > 0, "the v3 test must exercise the dynamics");
        }
    }

    #[test]
    fn v3_ties_are_uniform() {
        let key = key_of(5);
        let (mut a, mut b, mut c) = (0u64, 0u64, 0u64);
        for word in 0..30000u32 {
            let ta = bmask(TIE3, key, word, 0, 0, 1);
            let tb = bmask(TIE2, key, word, 0, 0, 2);
            a += ta.count_ones() as u64;
            b += (!ta & tb).count_ones() as u64;
            c += (!ta & !tb).count_ones() as u64;
        }
        let n = (a + b + c) as f64;
        for v in [a, b, c] {
            assert!((v as f64 / n - 1.0 / 3.0).abs() < 0.004, "{a} {b} {c}");
        }
    }

    #[test]
    fn modified_v2_matches_spec() {
        for mods in [MOD_LOOSE, MOD_B2, MOD_BC, MOD_B2 | MOD_BC, MOD_LOOSE | MOD_B2 | MOD_BC, MOD_INHERIT, MOD_INHERIT | MOD_LOOSE | MOD_BC] {
            for &(w, alpha) in &[([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8), ([0.1, 0.45, 0.45], 1.0), ([0.6, 0.0, 0.4], 0.9)] {
                let model = Rps2 { w, init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods };
                let mut sim = RpsSim::new(model, alpha, 128, 13);
                for _ in 0..30 {
                    let expect = reference_step_m(&sim.cur, &sim.th, sim.seed, sim.t, mods);
                    sim.step();
                    assert_eq!(sim.cur.a, expect.a, "mods {mods} w={w:?} t={}", sim.t);
                    assert_eq!(sim.cur.b, expect.b);
                    assert_eq!(sim.cur.c, expect.c);
                    assert_eq!(sim.cur.f, expect.f);
                }
            }
        }
    }

    #[test]
    fn vertex_a_with_only_a_is_life() {
        // spec section 9: vertex A, only A present -> exactly (asynchronous) Life B3/S23
        let life = Rule::parse("Life").unwrap();
        for alpha in [1.0, 0.9] {
            let mut bin = CpuSim::new(life, alpha, 128, 0.35, 5);
            let model = Rps2 { w: [1.0, 0.0, 0.0], init: [0.65, 0.35, 0.0, 0.0], variant: 2, mods: 0 };
            let mut rps = RpsSim::new(model, alpha, 128, 5);
            rps.cur.a = bin.cur.cells.clone();
            for _ in 0..100 {
                let cb = bin.step();
                let cr = rps.step();
                assert_eq!(cb.unstable, cr[0]);
                assert_eq!(rps.cur.a, bin.cur.cells);
                assert!(rps.cur.b.iter().chain(&rps.cur.c).all(|&x| x == 0));
            }
        }
    }

    #[test]
    fn birth_species_follow_weights() {
        let model = Rps2 { w: [0.2, 0.5, 0.3], init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods: 0 };
        let th = model.thresholds(1.0);
        let key = key_of(3);
        let (mut na, mut nb, mut n) = (0u64, 0u64, 0u64);
        for word in 0..20000u32 {
            let ma = bmask(th.wa, key, word, 1, 1, 1);
            let mb = bmask(th.wb, key, word, 1, 1, 2);
            na += ma.count_ones() as u64;
            nb += (!ma & mb).count_ones() as u64;
            n += 32;
        }
        let (fa, fb) = (na as f64 / n as f64, nb as f64 / n as f64);
        assert!((fa - 0.2).abs() < 0.005 && (fb - 0.5).abs() < 0.005, "{fa} {fb}");
    }

    #[test]
    fn events_account_for_every_change() {
        let model = Rps2 { w: [0.3, 0.4, 0.3], init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods: 0 };
        let mut sim = RpsSim::new(model, 0.8, 128, 11);
        for _ in 0..30 {
            let prev = sim.cur.to_bytes();
            sim.step();
            let next = sim.cur.to_bytes();
            let c = classify_events(&prev, &next, 128);
            let causes = c[4] + c[5] + c[6] + c[7] + c[8] + c[9] + c[10] + c[12] + c[13];
            assert_eq!(causes, c[19], "every change has exactly one cause");
            assert!(c[10] <= c[14] && c[11] <= c[15] && c[13] <= c[17]);
            assert_eq!(c[0] + c[1] + c[2] + c[3], 128 * 128);
        }
    }

    #[test]
    fn isolated_blocks() {
        let l = 64;
        let mut x = vec![0u8; l * l];
        let put = |x: &mut Vec<u8>, r: usize, c: usize, v: u8| x[r * l + c] = v;
        // pure A block in clear space
        for (r, c) in [(10, 10), (10, 11), (11, 10), (11, 11)] { put(&mut x, r, c, 1); }
        // mixed block across the torus seam
        for (r, c, v) in [(63, 63, 2), (63, 0, 3), (0, 63, 2), (0, 0, 2)] { put(&mut x, r, c, v); }
        // B block with a neighbour on its ring: not isolated
        for (r, c) in [(30, 30), (30, 31), (31, 30), (31, 31)] { put(&mut x, r, c, 2); }
        put(&mut x, 29, 32, 1);
        // 2x3 slab: contains 2x2 squares but none isolated
        for (r, c) in [(40, 40), (40, 41), (40, 42), (41, 40), (41, 41), (41, 42)] { put(&mut x, r, c, 3); }
        let c = count_isolated_blocks(&x, l);
        assert_eq!(&c[..6], &[2, 1, 0, 0, 0, 1]); // the seam block is 3B + 1C: unstable mixed
        assert_eq!(c[6 + block_comp_index(4, 0)], 1); // AAAA
        assert_eq!(c[6 + block_comp_index(0, 3)], 1); // BBBC
        let mut seen = std::collections::HashSet::new();
        for na in 0..=4 { for nb in 0..=4 - na { assert!(seen.insert(block_comp_index(na, nb))); assert_eq!(BLOCK_COMP_LABELS[block_comp_index(na, nb)].matches('A').count(), na); assert_eq!(BLOCK_COMP_LABELS[block_comp_index(na, nb)].matches('B').count(), nb); } }
        assert_eq!(seen.len(), 15);
    }

    #[test]
    fn paths() {
        let p = parse_path("M_BC>O>A", 5).unwrap();
        assert_eq!(p[0], [0.0, 0.5, 0.5]);
        assert_eq!(p[4], [1.0, 0.0, 0.0]);
        assert!((p[2][0] - 0.5).abs() < 1e-9); // midway along the median
        let q = parse_path("(1,1,0)>C", 3).unwrap();
        assert_eq!(q[0], [0.5, 0.5, 0.0]);
        assert_eq!(triangle(10).len(), 66);
    }
}

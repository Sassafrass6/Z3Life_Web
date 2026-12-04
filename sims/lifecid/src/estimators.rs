//! Entropy estimators (code lengths in bits per site), ported from
//! `async_cid_code/dk_cid/cid.py` and `async_cid_code/compress/compressors.py`.
//!
//! * `lz77`   exact unrestricted LZ77 factor count (overlaps allowed) along a Hilbert scan;
//!            code length C log2 C + 2 C log2(N / C)  (Martiniani, Chaikin & Levine 2019)
//! * `ctx4/8/12` adaptive causal context models in raster order, exact KT code length
//! * `st9`    next frame given the 3x3 block of the previous frame (torus), KT code length;
//!            `st9c4` adds 4 causal neighbours of the new frame
//!
//! Static estimators are normalised by their own mean on fair-coin data of the same
//! shape (the CID normalisation of Eq. C5), cached per (estimator, L).

use crate::philox::SplitMix;
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

// ------------------------------------------------------------------ Hilbert scan
/// (row, col) visited by a Hilbert curve on a 2^m x 2^m grid; same order as cid.hilbert_order.
pub fn hilbert_order(m: u32) -> Vec<(u32, u32)> {
    let n = 1u64 << m;
    (0..n * n)
        .map(|t0| {
            let (mut x, mut y, mut t, mut s) = (0u64, 0u64, t0, 1u64);
            while s < n {
                let rx = 1 & (t / 2);
                let ry = 1 & (t ^ rx);
                if ry == 0 && rx == 1 {
                    x = s - 1 - x;
                    y = s - 1 - y;
                }
                if ry == 0 {
                    std::mem::swap(&mut x, &mut y);
                }
                x += s * rx;
                y += s * ry;
                t /= 4;
                s *= 2;
            }
            (y as u32, x as u32)
        })
        .collect()
}

fn hilbert_cached(l: usize) -> std::sync::Arc<Vec<u32>> {
    static C: OnceLock<Mutex<HashMap<usize, std::sync::Arc<Vec<u32>>>>> = OnceLock::new();
    let map = C.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(v) = map.lock().unwrap().get(&l) {
        return v.clone();
    }
    let m = l.trailing_zeros();
    assert!(l.is_power_of_two(), "Hilbert scan needs L = 2^m");
    let idx: Vec<u32> = hilbert_order(m).into_iter().map(|(r, c)| r * l as u32 + c).collect();
    let v = std::sync::Arc::new(idx);
    map.lock().unwrap().insert(l, v.clone());
    v
}

/// Flatten a row-major L x L byte image along the Hilbert curve.
pub fn hilbert_flatten(x: &[u8], l: usize) -> Vec<u8> {
    let idx = hilbert_cached(l);
    idx.iter().map(|&i| x[i as usize]).collect()
}

// ------------------------------------------------------------------ SA-IS
const EMPTY: u32 = u32::MAX;

/// Suffix array by induced sorting (Nong, Zhang & Chan 2009). `s[i] < k`.
pub fn suffix_array(s: &[u32], k: usize) -> Vec<u32> {
    let n = s.len();
    if n == 0 {
        return vec![];
    }
    if n == 1 {
        return vec![0];
    }
    // types: true = S
    let mut st = vec![false; n];
    for i in (0..n - 1).rev() {
        st[i] = s[i] < s[i + 1] || (s[i] == s[i + 1] && st[i + 1]);
    }
    let is_lms = |i: usize| i > 0 && st[i] && !st[i - 1];
    let mut bkt = vec![0u32; k];
    for &c in s {
        bkt[c as usize] += 1;
    }
    let heads = |b: &[u32]| {
        let mut h = vec![0u32; k];
        let mut sum = 0;
        for c in 0..k {
            h[c] = sum;
            sum += b[c];
        }
        h
    };
    let tails = |b: &[u32]| {
        let mut t = vec![0u32; k];
        let mut sum = 0;
        for c in 0..k {
            sum += b[c];
            t[c] = sum;
        }
        t
    };
    let induce = |sa: &mut Vec<u32>| {
        // L-type: the virtual sentinel's predecessor n-1 is L-type and comes first in its bucket
        let mut h = heads(&bkt);
        let c = s[n - 1] as usize;
        sa[h[c] as usize] = (n - 1) as u32;
        h[c] += 1;
        for i in 0..n {
            let j = sa[i];
            if j != EMPTY && j > 0 && !st[j as usize - 1] {
                let c = s[j as usize - 1] as usize;
                sa[h[c] as usize] = j - 1;
                h[c] += 1;
            }
        }
        let mut t = tails(&bkt);
        for i in (0..n).rev() {
            let j = sa[i];
            if j != EMPTY && j > 0 && st[j as usize - 1] {
                let c = s[j as usize - 1] as usize;
                t[c] -= 1;
                sa[t[c] as usize] = j - 1;
            }
        }
    };

    // 1. sort LMS substrings
    let mut sa = vec![EMPTY; n];
    {
        let mut t = tails(&bkt);
        for i in (1..n).rev() {
            if is_lms(i) {
                let c = s[i] as usize;
                t[c] -= 1;
                sa[t[c] as usize] = i as u32;
            }
        }
    }
    induce(&mut sa);

    // 2. name LMS substrings
    let lms_sorted: Vec<u32> = sa.iter().copied().filter(|&j| is_lms(j as usize)).collect();
    let m = lms_sorted.len();
    if m == 0 {
        // no LMS positions: s is non-increasing, already sorted by induce from the sentinel
        return sa;
    }
    let mut name_of = vec![EMPTY; n];
    let mut name = 0u32;
    let mut prev: Option<usize> = None;
    let lms_equal = |a: usize, b: usize| -> bool {
        // compare LMS substrings starting at a and b (each runs to the next LMS position, inclusive)
        let mut d = 0;
        loop {
            let (ia, ib) = (a + d, b + d);
            if ia >= n || ib >= n {
                return false; // reaches the sentinel: unique
            }
            if s[ia] != s[ib] || st[ia] != st[ib] {
                return false;
            }
            if d > 0 && (is_lms(ia) || is_lms(ib)) {
                return is_lms(ia) && is_lms(ib);
            }
            d += 1;
        }
    };
    for &j in &lms_sorted {
        let j = j as usize;
        if let Some(p) = prev {
            if !lms_equal(p, j) {
                name += 1;
            }
        }
        name_of[j] = name;
        prev = Some(j);
    }
    let n_names = name as usize + 1;
    let lms_pos: Vec<u32> = (1..n).filter(|&i| is_lms(i)).map(|i| i as u32).collect();
    let reduced: Vec<u32> = lms_pos.iter().map(|&i| name_of[i as usize]).collect();

    // 3. sort LMS suffixes (recursively if names repeat)
    let order: Vec<u32> = if n_names == m {
        let mut o = vec![0u32; m];
        for (k_, &nm) in reduced.iter().enumerate() {
            o[nm as usize] = k_ as u32;
        }
        o
    } else {
        suffix_array(&reduced, n_names)
    };

    // 4. induce the full order from sorted LMS suffixes
    sa.iter_mut().for_each(|x| *x = EMPTY);
    let mut t = tails(&bkt);
    for &o in order.iter().rev() {
        let j = lms_pos[o as usize];
        let c = s[j as usize] as usize;
        t[c] -= 1;
        sa[t[c] as usize] = j;
    }
    induce(&mut sa);
    sa
}

/// Kasai's LCP: lcp[r] = LCP(suffix sa[r-1], suffix sa[r]); lcp[0] = 0.
pub fn lcp_kasai(s: &[u32], sa: &[u32]) -> Vec<u32> {
    let n = s.len();
    let mut rank = vec![0u32; n];
    for (r, &i) in sa.iter().enumerate() {
        rank[i as usize] = r as u32;
    }
    let mut lcp = vec![0u32; n];
    let mut h = 0usize;
    for i in 0..n {
        let r = rank[i] as usize;
        if r > 0 {
            let j = sa[r - 1] as usize;
            while i + h < n && j + h < n && s[i + h] == s[j + h] {
                h += 1;
            }
            lcp[r] = h as u32;
            h = h.saturating_sub(1);
        } else {
            h = 0;
        }
    }
    lcp
}

/// Longest previous factor (overlap allowed), Crochemore & Ilie (2008).
pub fn lpf_array(s: &[u32], k: usize) -> Vec<u32> {
    let n = s.len();
    let sa0 = suffix_array(s, k);
    let lcp0 = lcp_kasai(s, &sa0);
    let mut sa: Vec<i64> = sa0.iter().map(|&x| x as i64).collect();
    sa.push(-1);
    let mut lcp: Vec<u32> = lcp0;
    lcp.push(0);
    let mut lpf = vec![0u32; n];
    let mut stack: Vec<usize> = vec![0];
    for i in 1..=n {
        while let Some(&t) = stack.last() {
            if sa[i] < sa[t] {
                lpf[sa[t] as usize] = lcp[t].max(lcp[i]);
                lcp[i] = lcp[t].min(lcp[i]);
            } else if lcp[i] <= lcp[t] {
                lpf[sa[t] as usize] = lcp[t];
            } else {
                break;
            }
            stack.pop();
        }
        if i < n {
            stack.push(i);
        }
    }
    lpf
}

pub fn lz77_factor_count_u8(x: &[u8]) -> u64 {
    let n = x.len();
    if n == 0 {
        return 0;
    }
    let s: Vec<u32> = x.iter().map(|&v| v as u32).collect();
    let k = *s.iter().max().unwrap() as usize + 1;
    let lpf = lpf_array(&s, k);
    let (mut i, mut c) = (0usize, 0u64);
    while i < n {
        i += (lpf[i] as usize).max(1);
        c += 1;
    }
    c
}

pub fn lz_code_length(c: u64, n: usize) -> f64 {
    if c <= 1 {
        return 0.0;
    }
    let c = c as f64;
    c * c.log2() + 2.0 * c * (n as f64 / c).log2()
}

/// Raw LZ77 CID (bits per site) of a 1D sequence.
pub fn cid_raw_1d(x: &[u8]) -> f64 {
    lz_code_length(lz77_factor_count_u8(x), x.len()) / x.len() as f64
}

// ------------------------------------------------------------------ KT context models
fn lgamma(x: f64) -> f64 {
    libm::lgamma(x)
}

/// Exact adaptive KT code length (bits) from per-context counts (n0, n1).
pub fn kt_bits(n0: &[u64], n1: &[u64]) -> f64 {
    let lnpi = std::f64::consts::PI.ln();
    let mut lp = 0.0;
    for (&a, &b) in n0.iter().zip(n1) {
        if a + b == 0 {
            continue;
        }
        lp += lgamma(a as f64 + 0.5) + lgamma(b as f64 + 0.5) - lnpi - lgamma((a + b) as f64 + 1.0);
    }
    -lp / std::f64::consts::LN_2
}

pub const TEMPLATE12: [(i32, i32); 12] = [
    (0, -1), (-1, -1), (-1, 0), (-1, 1), (0, -2), (-2, 0), (-1, -2), (-1, 2),
    (-2, -1), (-2, 1), (0, -3), (-3, 0),
];

/// Causal context model with the first k (4, 8 or 12) template cells; raster order,
/// zero outside the image (no wrap). Bits per site. Binary images.
pub fn ctx2d(x: &[u8], l: usize, k: usize) -> f64 {
    ctx2d_m(x, l, k, 2)
}

/// KT (Dirichlet-1/2) code length in bits for one context with symbol counts `n`.
fn kt_bits_m(n: &[u64]) -> f64 {
    let m = n.len() as f64;
    let tot: u64 = n.iter().sum();
    if tot == 0 {
        return 0.0;
    }
    let mut lp = lgamma(m / 2.0) - m * lgamma(0.5) - lgamma(tot as f64 + m / 2.0);
    for &c in n {
        lp += lgamma(c as f64 + 0.5);
    }
    -lp / std::f64::consts::LN_2
}

/// Context model for an alphabet of m symbols (values 0..m). Each template cell contributes
/// ceil(log2 m) bits of context. For m = 2 this is exactly [`ctx2d`] of the paper.
pub fn ctx2d_m(x: &[u8], l: usize, k: usize, m: usize) -> f64 {
    let tpl = &TEMPLATE12[..k];
    let li = l as i32;
    let sym_bits = if m <= 2 { 1 } else { (usize::BITS - (m - 1).leading_zeros()) as usize };
    let ctx_bits = k * sym_bits;
    let ctx_of = |r: i32, c: i32| -> usize {
        let mut ctx = 0usize;
        for &(dr, dc) in tpl {
            let (rr, cc) = (r + dr, c + dc);
            let v = if rr >= 0 && rr < li && cc >= 0 && cc < li { x[(rr * li + cc) as usize] } else { 0 };
            ctx = (ctx << sym_bits) | v as usize;
        }
        ctx
    };
    let mut bits = 0.0;
    if ctx_bits <= 20 {
        let mut cnt = vec![0u64; (1usize << ctx_bits) * m];
        for r in 0..li {
            for c in 0..li {
                let k_ = ctx_of(r, c);
                cnt[k_ * m + x[(r * li + c) as usize] as usize] += 1;
            }
        }
        for ch in cnt.chunks(m) {
            bits += kt_bits_m(ch);
        }
    } else {
        let mut cnt: HashMap<usize, Vec<u64>> = HashMap::new();
        for r in 0..li {
            for c in 0..li {
                let k_ = ctx_of(r, c);
                cnt.entry(k_).or_insert_with(|| vec![0; m])[x[(r * li + c) as usize] as usize] += 1;
            }
        }
        // sum in key order so the result does not depend on the hash map's random iteration order
        let mut keys: Vec<&usize> = cnt.keys().collect();
        keys.sort_unstable();
        for k_ in keys {
            bits += kt_bits_m(&cnt[k_]);
        }
    }
    bits / (l * l) as f64
}

/// Space-time model: code `nxt` given the 3x3 block of `prev` (torus), plus `extra`
/// causal neighbours (0 or up to 4) of `nxt`. Returns (bits per site, KT regret bound per site).
pub fn st9(prev: &[u8], nxt: &[u8], l: usize, extra: usize) -> (f64, f64) {
    let nbits = 9 + extra;
    let nctx = 1usize << nbits;
    let mut n0 = vec![0u64; nctx];
    let mut n1 = vec![0u64; nctx];
    let mut n9 = vec![0u64; 512];
    for r in 0..l {
        for c in 0..l {
            let mut ctx = 0usize;
            for dr in [l - 1, 0, 1] {
                for dc in [l - 1, 0, 1] {
                    ctx = ctx * 2 + prev[((r + dr) % l) * l + (c + dc) % l] as usize;
                }
            }
            n9[ctx] += 1;
            for &(dr, dc) in &TEMPLATE12[..extra] {
                let (rr, cc) = (r as i32 + dr, c as i32 + dc);
                let v = if rr >= 0 && cc >= 0 && (cc as usize) < l { nxt[rr as usize * l + cc as usize] } else { 0 };
                ctx = ctx * 2 + v as usize;
            }
            if nxt[r * l + c] != 0 { n1[ctx] += 1 } else { n0[ctx] += 1 }
        }
    }
    let n = (l * l) as f64;
    let regret: f64 = n9.iter().filter(|&&v| v > 0).map(|&v| 0.5 * (v as f64).log2() + 1.0).sum();
    (kt_bits(&n0, &n1) / n, regret / n)
}

pub fn h2(p: f64) -> f64 {
    if p <= 0.0 || p >= 1.0 {
        return 0.0;
    }
    -(p * p.log2() + (1.0 - p) * (1.0 - p).log2())
}

// ------------------------------------------------------------------ static estimator registry
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Static {
    Lz77,
    Ctx4,
    Ctx8,
    Ctx12,
}

impl Static {
    pub fn parse(s: &str) -> Result<Static, String> {
        match s.trim().to_lowercase().as_str() {
            "lz77" | "cid" => Ok(Static::Lz77),
            "ctx4" => Ok(Static::Ctx4),
            "ctx8" => Ok(Static::Ctx8),
            "ctx12" => Ok(Static::Ctx12),
            o => Err(format!("unknown estimator '{o}' (lz77, ctx4, ctx8, ctx12)")),
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            Static::Lz77 => "lz77",
            Static::Ctx4 => "ctx4",
            Static::Ctx8 => "ctx8",
            Static::Ctx12 => "ctx12",
        }
    }
    /// Raw bits per site of a row-major L x L image with symbols 0..m.
    pub fn raw_m(&self, x: &[u8], l: usize, m: usize) -> f64 {
        match self {
            Static::Lz77 => cid_raw_1d(&hilbert_flatten(x, l)),
            Static::Ctx4 => ctx2d_m(x, l, 4, m),
            Static::Ctx8 => ctx2d_m(x, l, 8, m),
            Static::Ctx12 => ctx2d_m(x, l, 12, m),
        }
    }
    pub fn raw(&self, x: &[u8], l: usize) -> f64 {
        self.raw_m(x, l, 2)
    }
    /// Normalised by the mean raw value of uniform random m-symbol images of the same size
    /// (m = 2: fair coin, the CID normalisation; m = 4: as cid4 in explore/rps3.py).
    pub fn normalised_m(&self, x: &[u8], l: usize, m: usize) -> f64 {
        self.raw_m(x, l, m) / reference(*self, l, m)
    }
    pub fn normalised(&self, x: &[u8], l: usize) -> f64 {
        self.normalised_m(x, l, 2)
    }
}

pub const BERNOULLI_SAMPLES: usize = 8;

pub fn bernoulli_ref(e: Static, l: usize) -> f64 {
    reference(e, l, 2)
}

/// Mean raw code length of uniform random images with m symbols.
pub fn reference(e: Static, l: usize, m: usize) -> f64 {
    static C: OnceLock<Mutex<HashMap<(Static, usize, usize), f64>>> = OnceLock::new();
    let map = C.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(&v) = map.lock().unwrap().get(&(e, l, m)) {
        return v;
    }
    assert!(m >= 2);
    if !m.is_power_of_two() {
        // uniform symbols 0..m from 32-bit words (multiply-high)
        use rayon::prelude::*;
        let v: f64 = (0..BERNOULLI_SAMPLES)
            .into_par_iter()
            .map(|k| {
                let mut rng = SplitMix(0xB0B0_0000 + k as u64 * 7919 + l as u64 + ((m as u64) << 48));
                let x: Vec<u8> = (0..l * l).map(|_| (((rng.next_u64() >> 32) * m as u64) >> 32) as u8).collect();
                e.raw_m(&x, l, m)
            })
            .sum::<f64>()
            / BERNOULLI_SAMPLES as f64;
        map.lock().unwrap().insert((e, l, m), v);
        return v;
    }
    let b = m.trailing_zeros() as usize;
    use rayon::prelude::*;
    let v: f64 = (0..BERNOULLI_SAMPLES)
        .into_par_iter()
        .map(|k| {
            let salt = if m == 2 { 0 } else { (m as u64) << 48 };
            let mut rng = SplitMix(0xB0B0_0000 + k as u64 * 7919 + l as u64 + salt);
            let mut x = vec![0u8; l * l];
            let per = 64 / b;
            for chunk in x.chunks_mut(per) {
                let r = rng.next_u64();
                for (j, v) in chunk.iter_mut().enumerate() {
                    *v = (r >> (j * b) & (m as u64 - 1)) as u8;
                }
            }
            e.raw_m(&x, l, m)
        })
        .sum::<f64>()
        / BERNOULLI_SAMPLES as f64;
    map.lock().unwrap().insert((e, l, m), v);
    v
}

/// Uniform random permutation of the cells (keeps the density).
pub fn site_shuffle(x: &[u8], seed: u64) -> Vec<u8> {
    let mut y = x.to_vec();
    let mut rng = SplitMix(seed);
    for i in (1..y.len()).rev() {
        let j = rng.below(i as u64 + 1) as usize;
        y.swap(i, j);
    }
    y
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_sa(s: &[u32]) -> Vec<u32> {
        let mut v: Vec<u32> = (0..s.len() as u32).collect();
        v.sort_by(|&a, &b| s[a as usize..].cmp(&s[b as usize..]));
        v
    }

    #[test]
    fn sais_matches_naive() {
        let mut rng = SplitMix(1);
        for n in [1usize, 2, 3, 5, 8, 17, 64, 200, 1000, 3000] {
            for k in [2usize, 3, 4] {
                for density in [1u64, 3, 8] {
                    let s: Vec<u32> = (0..n).map(|_| if rng.below(16) < density { (1 + rng.below(k as u64 - 1)) as u32 } else { 0 }).collect();
                    assert_eq!(suffix_array(&s, k), naive_sa(&s), "n={n} k={k}");
                }
            }
        }
        for s in [vec![0u32; 100], vec![1u32; 37], (0..50).map(|i| (i % 2) as u32).collect::<Vec<_>>(),
                  (0..60).map(|i| (i % 3 == 0) as u32).collect()] {
            assert_eq!(suffix_array(&s, 2), naive_sa(&s));
        }
    }

    fn naive_lz(x: &[u8]) -> u64 {
        let n = x.len();
        let (mut i, mut c) = (0, 0);
        while i < n {
            let mut best = 0;
            for j in 0..i {
                let mut l = 0;
                while i + l < n && x[j + l] == x[i + l] {
                    l += 1;
                }
                best = best.max(l);
            }
            i += best.max(1);
            c += 1;
        }
        c
    }

    #[test]
    fn lz77_matches_naive() {
        // Martiniani et al.'s example: abcbabababab -> 6 factors
        let ex: Vec<u8> = "abcbabababab".bytes().map(|b| b - b'a').collect();
        assert_eq!(lz77_factor_count_u8(&ex), 6);
        let mut rng = SplitMix(5);
        for n in [10usize, 100, 777, 2000] {
            for d in [1u64, 4, 8] {
                let x: Vec<u8> = (0..n).map(|_| (rng.below(16) < d) as u8).collect();
                assert_eq!(lz77_factor_count_u8(&x), naive_lz(&x));
            }
        }
    }

    #[test]
    fn kt_on_bernoulli() {
        // ctx4 on Bernoulli(0.05): ~ h2(0.05) = 0.286 (paper Sec. III B)
        let l = 256;
        let mut rng = SplitMix(9);
        let x: Vec<u8> = (0..l * l).map(|_| (rng.below(1000) < 50) as u8).collect();
        let v = ctx2d(&x, l, 4);
        assert!((v - h2(0.05)).abs() < 0.01, "{v}");
    }
}

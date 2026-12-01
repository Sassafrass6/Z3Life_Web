//! Counter-based random numbers (Philox4x32-10, Salmon et al. 2011).
//!
//! Every random bit used by a simulation is a pure function of
//! (key, word, row, step, call). The CPU and GPU engines therefore produce
//! bit-identical trajectories, and skipping words that need no randomness
//! does not shift any other word's stream.

const M0: u32 = 0xD251_1F53;
const M1: u32 = 0xCD9E_8D57;
const W0: u32 = 0x9E37_79B9;
const W1: u32 = 0xBB67_AE85;

/// Step value reserved for the initial condition stream.
pub const T_INIT: u32 = 0xFFFF_FFFF;

#[inline(always)]
pub fn philox4x32(ctr: [u32; 4], key: [u32; 2]) -> [u32; 4] {
    let mut c = ctr;
    let mut k = key;
    for _ in 0..10 {
        let p0 = (M0 as u64) * (c[0] as u64);
        let p1 = (M1 as u64) * (c[2] as u64);
        c = [
            ((p1 >> 32) as u32) ^ c[1] ^ k[0],
            p1 as u32,
            ((p0 >> 32) as u32) ^ c[3] ^ k[1],
            p0 as u32,
        ];
        k[0] = k[0].wrapping_add(W0);
        k[1] = k[1].wrapping_add(W1);
    }
    c
}

/// 32 independent Bernoulli(p / 2^32) lanes for stream (word, row, t).
/// Bits of the threshold are consumed MSB first; lanes leave the comparison as
/// soon as their uniform deviate differs from the threshold, so typically only
/// 6-8 random words are needed.
#[inline(always)]
pub fn bern32(p: u32, key: [u32; 2], word: u32, row: u32, t: u32) -> u32 {
    bern32s(p, key, word, row, t, 0)
}

/// As [`bern32`], from independent stream `stream` (the call counter starts at stream << 16).
/// Stream 0 is the update mask; models with extra randomness (species draws) use 1, 2, ...
#[inline(always)]
pub fn bern32s(p: u32, key: [u32; 2], word: u32, row: u32, t: u32, stream: u32) -> u32 {
    let mut lt = 0u32;
    let mut und = !0u32;
    let mut j = stream << 16;
    let mut buf = [0u32; 4];
    let mut bi = 4usize;
    let mut k = 32;
    while k > 0 {
        k -= 1;
        if bi == 4 {
            buf = philox4x32([word, row, t, j], key);
            j += 1;
            bi = 0;
        }
        let r = buf[bi];
        bi += 1;
        if (p >> k) & 1 == 1 {
            lt |= und & !r;
            und &= r;
        } else {
            und &= !r;
        }
        if und == 0 {
            break;
        }
    }
    lt
}

/// Bernoulli mask from a threshold pair (see [`threshold`]); probability 0 and 1 cost nothing.
#[inline(always)]
pub fn bmask(th: (u32, bool), key: [u32; 2], word: u32, row: u32, t: u32, stream: u32) -> u32 {
    if th.1 {
        !0
    } else if th.0 == 0 {
        0
    } else {
        bern32s(th.0, key, word, row, t, stream)
    }
}

/// Probability -> 32-bit threshold. Returns (threshold, all) where `all` means
/// probability one (every lane set). The effective probability is threshold / 2^32.
pub fn threshold(prob: f64) -> (u32, bool) {
    if prob >= 1.0 {
        return (u32::MAX, true);
    }
    if prob <= 0.0 {
        return (0, false);
    }
    let v = (prob * 4294967296.0).round();
    if v >= 4294967296.0 { (u32::MAX, true) } else { (v as u32, false) }
}

pub fn effective_prob(prob: f64) -> f64 {
    let (p, all) = threshold(prob);
    if all { 1.0 } else { p as f64 / 4294967296.0 }
}

pub fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

pub fn key_of(seed: u64) -> [u32; 2] {
    [seed as u32, (seed >> 32) as u32]
}

/// A small sequential generator for host-side needs (shuffles, reference strings).
pub struct SplitMix(pub u64);
impl SplitMix {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform integer in [0, n) (Lemire's method, negligible bias for n << 2^64).
    pub fn below(&mut self, n: u64) -> u64 {
        ((self.next_u64() as u128 * n as u128) >> 64) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_answer() {
        // Random123 known-answer vectors for philox4x32_10.
        assert_eq!(philox4x32([0, 0, 0, 0], [0, 0]), [0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8]);
        assert_eq!(
            philox4x32([!0, !0, !0, !0], [!0, !0]),
            [0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd]
        );
        assert_eq!(
            philox4x32([0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344], [0xa4093822, 0x299f31d0]),
            [0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1]
        );
    }

    #[test]
    fn bernoulli_rate() {
        for &prob in &[0.05, 0.3953, 0.5, 0.911, 0.999] {
            let (p, _) = threshold(prob);
            let mut ones = 0u64;
            let n = 200_000u32;
            for w in 0..n {
                ones += bern32(p, [7, 9], w, 3, 11).count_ones() as u64;
            }
            let f = ones as f64 / (32.0 * n as f64);
            let sd = (prob * (1.0 - prob) / (32.0 * n as f64)).sqrt();
            assert!((f - prob).abs() < 5.0 * sd, "prob {prob}: got {f}");
        }
    }
}

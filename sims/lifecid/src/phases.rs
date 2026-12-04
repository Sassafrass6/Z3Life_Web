//! Spatial phase classification of one frame, for catching coexisting phases (e.g. an active A gas trapped
//! inside static G blocks).
//!
//! Every cell is marked unstable if some outcome of the random draws would change it (exact, from the
//! rule: `v5::step_cell`). The lattice is cut into BLOCK x BLOCK blocks; a block is active if at least
//! ACTIVE_FRAC of its cells are unstable. An active Life gas has about 26% unstable cells, a crystal well
//! under 1%, and isolated blinkers in Life ash give at most a few cells per block, so the two are far apart.
//! Active blocks are joined into patches (8-connected on the torus); a patch spans the lattice if it
//! touches every block row or every block column. A frame is
//!   static   if under 2% of its area is active,
//!   active   if over 95% is (quiet spots inside a gas are ash fluctuations),
//!   coexist  otherwise, "enclosed" when no active patch spans the lattice.
//! The static region is labelled by its live types with at least 15% of its live cells, largest first. The
//! The active-block (area) fraction `active_frac` is the order parameter rho_b: unlike chi it ignores isolated
//! flickers, which cannot spread; `flicker_frac` is chi outside active blocks, `chi_active` chi inside them.
//! The active region can hold several distinct phases side by side (e.g. an A gas and a B gas in one G cage): each
//! active block is assigned its most common live type, and every type that dominates at least 10% of the
//! active blocks (and at least 2 blocks) is listed as its own active phase, separated by " | ".

use crate::v5::{self, V5Th};
use serde_json::{json, Value};

pub const BLOCK: usize = 8;
pub const ACTIVE_FRAC: f64 = 0.10;
const LETTERS: [char; 7] = ['.', 'A', 'B', 'C', 'O', 'P', 'G'];

fn region_label(c: &[u64; 7]) -> String {
    let cells: u64 = c.iter().sum();
    let live: u64 = c[1..].iter().sum();
    if cells == 0 {
        return "-".into();
    }
    if (live as f64) < 0.02 * cells as f64 {
        return "empty".into();
    }
    let mut t: Vec<(u64, usize)> = (1..7).filter(|&q| c[q] as f64 >= 0.15 * live as f64).map(|q| (c[q], q)).collect();
    t.sort_by(|a, b| b.cmp(a));
    t.iter().map(|&(_, q)| LETTERS[q].to_string()).collect::<Vec<_>>().join("+")
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Classify a frame (raw cell bytes, FRESH bits kept). Returns the summary and whether it is a coexistence.
pub fn classify(raw: &[u8], l: usize, th: &V5Th) -> (Value, bool) {
    let flags = v5::product_flags(raw, l, th);
    let nb = l.div_ceil(BLOCK);
    let mut unst = vec![0u32; nb * nb];
    let mut ncell = vec![0u32; nb * nb];
    let mut types = vec![[0u64; 7]; nb * nb];
    let mut n_unst = 0u64;
    for i in 0..l * l {
        let (y, x) = (i / l, i % l);
        let b = (y / BLOCK) * nb + x / BLOCK;
        let (_, u, _) = v5::step_cell(raw, &flags, l, i, th, [0, 0], 0);
        unst[b] += u as u32;
        n_unst += u as u64;
        ncell[b] += 1;
        types[b][(raw[i] & 7) as usize] += 1;
    }
    let active: Vec<bool> = (0..nb * nb).map(|b| unst[b] as f64 >= ACTIVE_FRAC * ncell[b] as f64).collect();
    let (mut ca, mut cs) = ([0u64; 7], [0u64; 7]);
    for b in 0..nb * nb {
        let dst = if active[b] { &mut ca } else { &mut cs };
        for q in 0..7 {
            dst[q] += types[b][q];
        }
    }
    let area = (l * l) as f64;
    // unstable cells inside active blocks (spreading activity) and outside them (isolated flickers in frozen regions)
    let unst_act: u64 = (0..nb * nb).filter(|&b| active[b]).map(|b| unst[b] as u64).sum();
    let af = ca.iter().sum::<u64>() as f64 / area;
    // patches of active blocks
    let mut par: Vec<usize> = (0..nb * nb).collect();
    for by in 0..nb {
        for bx in 0..nb {
            let b = by * nb + bx;
            if !active[b] {
                continue;
            }
            for (dy, dx) in [(0, 1), (1, 0), (1, 1), (1, nb - 1)] {
                let c = ((by + dy) % nb) * nb + (bx + dx) % nb;
                if active[c] {
                    let (r1, r2) = (find(&mut par, b), find(&mut par, c));
                    if r1 != r2 {
                        par[r1.max(r2)] = r1.min(r2);
                    }
                }
            }
        }
    }
    let mut patches: std::collections::HashMap<usize, (u64, Vec<bool>, Vec<bool>)> = std::collections::HashMap::new();
    for b in 0..nb * nb {
        if active[b] {
            let r = find(&mut par, b);
            let e = patches.entry(r).or_insert_with(|| (0, vec![false; nb], vec![false; nb]));
            e.0 += ncell[b] as u64;
            e.1[b / nb] = true;
            e.2[b % nb] = true;
        }
    }
    let spans = patches.values().any(|(_, rows, cols)| rows.iter().all(|&v| v) || cols.iter().all(|&v| v));
    let largest = patches.values().map(|p| p.0).max().unwrap_or(0) as f64 / area;
    // distinct active phases: dominant live type per active block
    let dom = |b: usize| (1..7).max_by_key(|&q| (types[b][q], std::cmp::Reverse(q))).filter(|&q| types[b][q] > 0);
    let mut dcount = [0usize; 7];
    let n_act = active.iter().filter(|&&a| a).count();
    for b in 0..nb * nb {
        if active[b] {
            if let Some(q) = dom(b) {
                dcount[q] += 1;
            }
        }
    }
    let mut aph: Vec<(usize, usize)> = (1..7).filter(|&q| dcount[q] >= 2 && dcount[q] as f64 >= 0.1 * n_act as f64).map(|q| (dcount[q], q)).collect();
    aph.sort_by(|a, b| b.cmp(a));
    let active_label = if aph.is_empty() { region_label(&ca) } else { aph.iter().map(|&(_, q)| LETTERS[q].to_string()).collect::<Vec<_>>().join(" | ") };
    let kind = if af < 0.02 { "static" } else if af > 0.95 { "active" } else { "coexist" };
    let label = match kind {
        "static" => format!("static[{}]", region_label(&cs)),
        "active" => format!("active[{}]", active_label),
        _ => format!("active[{}] {} static[{}]", active_label, if spans { "with" } else { "enclosed in" }, region_label(&cs)),
    };
    // block map: upper case = active block, lower case = static block, by its most common live type; '.' = no live cells
    let map: String = (0..nb * nb)
        .map(|b| {
            let t = &types[b];
            let _ = t;
            match dom(b) {
                None => '.',
                Some(q) => if active[b] { LETTERS[q] } else { LETTERS[q].to_ascii_lowercase() },
            }
        })
        .collect();
    let frac = |c: &[u64; 7]| -> Vec<f64> {
        let s: u64 = c.iter().sum();
        c.iter().map(|&v| if s == 0 { 0.0 } else { v as f64 / s as f64 }).collect()
    };
    let v = json!({
        "kind": kind, "label": label, "enclosed": kind == "coexist" && !spans,
        "active_frac": af, "unstable_frac": n_unst as f64 / area,
        "chi_active": unst_act as f64 / area, "flicker_frac": (n_unst - unst_act) as f64 / area,
        "n_patches": patches.len(), "n_active_phases": aph.len(),
        "active_phase_blocks": aph.iter().map(|&(n, q)| json!([LETTERS[q].to_string(), n])).collect::<Vec<_>>(), "largest_patch_frac": largest,
        "active_comp": frac(&ca), "static_comp": frac(&cs),
        "comp_types": ["empty", "A", "B", "C", "O", "P", "G"],
        "block": BLOCK, "map": map,
    });
    (v, kind == "coexist")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v5::{V5, A, G};

    #[test]
    fn gas_inside_green() {
        // 64 x 64: a static ring of G (2x2 blocks are still for G: 1-4 family neighbours, no killers),
        // filled with a random-ish A soup in a 32 x 32 window, rest empty
        let l = 64;
        let m = V5 { w: [0.4, 0.3, 0.3], weighted_births: true, plain_pincer: true, v7: true, green_no_vote: true, ..Default::default() };
        let th = m.thresholds(0.6);
        let mut x = vec![0u8; l * l];
        let mut s = 12345u64;
        for y in 16..48 {
            for xx in 16..48 {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                if (s >> 33) % 100 < 36 {
                    x[y * l + xx] = A;
                }
            }
        }
        // G frame two cells thick around the window, as a checkerboard of 2x2 still blocks
        for y in 12..52 {
            for xx in 12..52 {
                let inside = (16..48).contains(&y) && (16..48).contains(&xx);
                if !inside && (y / 2 + xx / 2) % 2 == 0 {
                    x[y * l + xx] = G;
                }
            }
        }
        let (v, co) = classify(&x, l, &th);
        assert!(co, "{v}");
        assert_eq!(v["enclosed"], true, "{v}");
        assert!(v["label"].as_str().unwrap().starts_with("active[A]"), "{v}");
        let (u, ca, fl) = (v["unstable_frac"].as_f64().unwrap(), v["chi_active"].as_f64().unwrap(), v["flicker_frac"].as_f64().unwrap());
        assert!((u - ca - fl).abs() < 1e-12 && ca > 0.0, "{v}");
        // all empty: static, no patches
        let (v, co) = classify(&vec![0u8; l * l], l, &th);
        assert!(!co && v["kind"] == "static", "{v}");
    }
}

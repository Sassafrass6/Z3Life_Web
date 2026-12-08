//! `v5path`: one seed of TriLife v5/v7.x run along a path in (weights, alpha), with every frame saved.
//!
//! alpha(t) is a function of the step: "const:A" or "sigmoid:AMAX,T0,TAU", a Boltzmann sigmoid
//! s(t) = 1 / (1 + exp(-(t - T0)/TAU)) shifted and rescaled so alpha(0) = 0 exactly and alpha -> AMAX:
//!     alpha(t) = AMAX * (s(t) - s(0)) / (1 - s(0)).
//! Frame 0 is the initial grid (alpha(0) = 0, nothing moves). Frame n (n >= 1) is made by step n-1 run at
//! alpha(n) with the weights in force at frame n. Weights: the starting point, then "STEP>wA,wB,wC;..." meaning
//! frames from STEP on use those weights (normalised to sum 1; values within 1e-9 of 1/3 are set to 1/3
//! exactly, because v7.x tests w > 1/3).
//! Same initial grid (init_grid, seed_key(seed), density 0.4) and Philox key as v5sweep with that seed; the CPU
//! stepper is bit-identical to the GPU one (v5::tests::gpu_matches_cpu).
//! Output in OUT/: frames/f_NNNNNN.bin (L*L bytes, type 0-6), log.jsonl (one line per frame: step, alpha,
//! alpha_eff, w, counts), meta.json (every argument, so the run can be replayed or extended).

use crate::philox::effective_prob;
use crate::v5::{self, V5};
use crate::v5proto::seed_key;
use serde_json::json;
use std::io::Write;

#[derive(Clone, Debug)]
pub enum AlphaCurve {
    Const(f64),
    Sigmoid { amax: f64, t0: f64, tau: f64 },
}

impl AlphaCurve {
    pub fn parse(s: &str) -> Result<AlphaCurve, String> {
        let (kind, rest) = s.split_once(':').ok_or("--alpha needs const:A or sigmoid:AMAX,T0,TAU")?;
        let v: Vec<f64> = rest.split(',').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| format!("bad numbers in '{s}'"))?;
        match (kind.trim(), v.len()) {
            ("const", 1) => Ok(AlphaCurve::Const(v[0])),
            ("sigmoid", 3) if v[2] > 0.0 => Ok(AlphaCurve::Sigmoid { amax: v[0], t0: v[1], tau: v[2] }),
            _ => Err(format!("bad --alpha '{s}' (const:A or sigmoid:AMAX,T0,TAU with TAU > 0)")),
        }
    }
    pub fn at(&self, t: f64) -> f64 {
        match *self {
            AlphaCurve::Const(a) => a,
            AlphaCurve::Sigmoid { amax, t0, tau } => {
                let s = |x: f64| 1.0 / (1.0 + (-(x - t0) / tau).exp());
                (amax * (s(t) - s(0.0)) / (1.0 - s(0.0))).clamp(0.0, 1.0)
            }
        }
    }
}

pub fn parse_w(s: &str) -> Result<[f64; 3], String> {
    let v: Vec<f64> = s.split(',').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| format!("bad weights '{s}'"))?;
    if v.len() != 3 || v.iter().any(|&x| x < 0.0) || v.iter().sum::<f64>() <= 0.0 {
        return Err(format!("bad weights '{s}' (three non-negative numbers)"));
    }
    let sum: f64 = v.iter().sum();
    Ok(std::array::from_fn(|i| {
        let x = v[i] / sum;
        if (x - 1.0 / 3.0).abs() < 1e-9 { 1.0 / 3.0 } else { x }
    }))
}

/// "STEP>wA,wB,wC;STEP>..." -> sorted (step, weights)
pub fn parse_wsched(s: &str) -> Result<Vec<(u32, [f64; 3])>, String> {
    let mut v = vec![];
    for item in s.split(';').map(str::trim).filter(|x| !x.is_empty()) {
        let (st, w) = item.split_once('>').ok_or(format!("bad schedule item '{item}' (STEP>wA,wB,wC)"))?;
        v.push((st.trim().parse::<u32>().map_err(|_| format!("bad step in '{item}'"))?, parse_w(w)?));
    }
    v.sort_by_key(|x| x.0);
    Ok(v)
}

pub fn run(model: V5, seed: u64, l: usize, steps: u32, alpha: &AlphaCurve, w0: [f64; 3], wsched: &[(u32, [f64; 3])], meta: serde_json::Value, out: &str) {
    let fdir = format!("{out}/frames");
    std::fs::create_dir_all(&fdir).unwrap();
    std::fs::write(format!("{out}/meta.json"), serde_json::to_string_pretty(&meta).unwrap()).unwrap();
    let key = seed_key(seed);
    let mut x = v5::init_grid(l, model.density, key);
    let mut tmp = vec![0u8; x.len()];
    let mut log = std::io::BufWriter::new(std::fs::File::create(format!("{out}/log.jsonl")).unwrap());
    let w_at = |n: u32| wsched.iter().rev().find(|(s, _)| *s <= n).map_or(w0, |x| x.1);
    let n = (l * l) as f64;
    let save = |x: &[u8], f: u32| std::fs::write(format!("{fdir}/f_{f:06}.bin"), x).unwrap();
    // frame 0: the initial grid, counted with the frame-0 weights at alpha 0 (counts only, no step)
    let th0 = V5 { w: w_at(0), ..model }.thresholds(0.0);
    let c0 = v5::counts(&x, l, &th0);
    save(&x, 0);
    let line = |f: u32, a: f64, w: [f64; 3], c: &[u64; v5::NCOUNTS]| {
        json!({"frame": f, "alpha": a, "alpha_eff": effective_prob(a), "w": w,
               "rho": {"Y": c[1] as f64 / n, "B": c[2] as f64 / n, "R": c[3] as f64 / n, "O": c[4] as f64 / n, "P": c[5] as f64 / n, "G": c[6] as f64 / n},
               "unstable": c[0] as f64 / n, "changed": c[7] as f64 / n})
    };
    writeln!(log, "{}", line(0, 0.0, w_at(0), &c0)).unwrap();
    for f in 1..=steps {
        let a = alpha.at(f as f64);
        let w = w_at(f);
        let th = V5 { w, ..model }.thresholds(a);
        // step index f-1: the same Philox counter v5sweep uses for its (f-1)th step
        let cs = v5::step(&x, &mut tmp, l, &th, key, f - 1);
        std::mem::swap(&mut x, &mut tmp);
        save(&x, f);
        // densities of the new frame (step counts the old one); changed = cells that changed in this step
        let mut c = v5::counts(&x, l, &th);
        c[7] = cs[7];
        writeln!(log, "{}", line(f, a, w, &c)).unwrap();
    }
    log.flush().unwrap();
    eprintln!("[v5path] seed {seed}, L {l}: {steps} steps, frames 0..={steps} in {out}");
}

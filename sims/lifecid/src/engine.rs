//! Backend-independent batch driver. A batch is a set of replicas with the same L and model
//! kind; each has its own model parameters, alpha, seed and plan (steps, snapshot steps).

use crate::cpu::{unstable_mask, CpuSim, Grid};
use crate::gpu::{Gpu, GpuBatch, Kind, RepGpu, MAX_BLOCK};
use crate::philox::{key_of, splitmix64, threshold};
use crate::rps::{self, Rps2, RpsGrid, RpsSim};
use crate::rule::Rule;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Model {
    /// binary outer-totalistic rule; initial density d0
    LifeLike { rule: Rule, d0: f64 },
    /// coordination-order RPS v2 at triangle point w
    Rps2(Rps2),
}

impl Model {
    pub fn kind(&self) -> Kind {
        match self {
            Model::LifeLike { .. } => Kind::Binary,
            Model::Rps2(_) => Kind::Rps2,
        }
    }
    /// symbols per cell (2 or 4)
    pub fn alphabet(&self) -> usize {
        match self {
            Model::LifeLike { .. } => 2,
            Model::Rps2(_) => 4,
        }
    }
    pub fn name(&self) -> String {
        match self {
            Model::LifeLike { rule, .. } => rule.name(),
            Model::Rps2(m) => format!("RPS{}{}", m.variant, rps::mods_suffix(m.mods)),
        }
    }
    /// identifies the model in output files (the "bs" field)
    pub fn label(&self) -> String {
        match self {
            Model::LifeLike { rule, .. } => rule.to_string(),
            Model::Rps2(m) => m.label(),
        }
    }
    fn id(&self) -> u64 {
        match self {
            Model::LifeLike { rule, d0 } => rule.id() ^ (threshold(*d0).0 as u64) << 24,
            Model::Rps2(m) => {
                let mut h = m.id();
                for v in m.init {
                    h = splitmix64(h ^ threshold(v).0 as u64);
                }
                h
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Replica {
    pub model: Model,
    pub alpha: f64,
    pub l: usize,
    pub seed: u64, // user-facing seed index
    /// time scale: tau = time_alpha * steps (None: tau = alpha * steps, updates per cell)
    pub time_alpha: Option<f64>,
    /// corner rates (A, B, C) when alpha was set from a plane over the triangle (record only)
    pub alpha_plane: Option<[f64; 3]>,
}

impl Replica {
    /// Philox key: distinct, reproducible stream for each (model, alpha, L, seed, tag).
    pub fn key(&self, tag: u64) -> u64 {
        let (p, all) = threshold(self.alpha);
        let mut h = splitmix64(self.model.id() ^ 0x5151_0000_0000_0000);
        h = splitmix64(h ^ (p as u64 | (all as u64) << 32));
        h = splitmix64(h ^ (self.l as u64) << 8);
        h = splitmix64(h ^ self.seed);
        splitmix64(h ^ tag)
    }
}

/// A configuration read back from a backend.
#[derive(Clone)]
pub enum Snap {
    Bin(Grid),
    Rps(RpsGrid),
}

impl Snap {
    pub fn l(&self) -> usize {
        match self {
            Snap::Bin(g) => g.l,
            Snap::Rps(g) => g.l,
        }
    }
    /// row-major symbols (0/1, or 0..3 = empty, A, B, C)
    pub fn to_bytes(&self) -> Vec<u8> {
        match self {
            Snap::Bin(g) => g.to_bytes(),
            Snap::Rps(g) => g.to_bytes(),
        }
    }
    /// live cells, and per-species counts for RPS
    pub fn populations(&self) -> Vec<u64> {
        match self {
            Snap::Bin(g) => vec![g.popcount()],
            Snap::Rps(g) => g.counts().to_vec(),
        }
    }
    pub fn unstable(&self, model: &Model) -> u64 {
        match (self, model) {
            (Snap::Bin(g), Model::LifeLike { rule, .. }) => unstable_mask(g, rule).popcount(),
            (Snap::Rps(g), Model::Rps2(m)) => rps::unstable_count_model(g, m),
            _ => panic!("snapshot / model mismatch"),
        }
    }
    pub fn as_bin(&self) -> Option<&Grid> {
        match self {
            Snap::Bin(g) => Some(g),
            _ => None,
        }
    }
}

pub struct Plan {
    pub n_steps: u32,
    pub snaps: Vec<u32>, // sorted, unique; state x^t after t steps
    pub stop_on_absorb: bool,
}

pub enum Event {
    /// state x^t at a planned snapshot step
    Snap { rep: usize, t: u32, snap: Snap },
    /// replica absorbed: x^t has no unstable cell (frozen from here on)
    Absorbed { rep: usize, t: u32, snap: Snap },
}

pub enum CpuAny {
    Bin(CpuSim),
    Rps(RpsSim),
}

impl CpuAny {
    fn step(&mut self) -> [u64; 4] {
        match self {
            CpuAny::Bin(s) => {
                let st = s.step();
                [st.unstable, st.alive, 0, 0]
            }
            CpuAny::Rps(s) => s.step(),
        }
    }
    fn snap(&self) -> Snap {
        match self {
            CpuAny::Bin(s) => Snap::Bin(s.cur.clone()),
            CpuAny::Rps(s) => Snap::Rps(s.cur.clone()),
        }
    }
}

pub enum Backend<'a> {
    Cpu { sims: Vec<CpuAny>, done: Vec<bool>, t: u32 },
    Gpu(GpuBatch<'a>),
}

impl<'a> Backend<'a> {
    pub fn new(gpu: Option<&'a Gpu>, reps: &[Replica], tag: u64) -> Backend<'a> {
        let l = reps[0].l;
        let kind = reps[0].model.kind();
        assert!(reps.iter().all(|r| r.l == l && r.model.kind() == kind));
        match gpu {
            Some(g) => {
                let parts: Vec<(RepGpu, Vec<u32>)> = reps
                    .par_iter()
                    .map(|r| {
                        let seed = r.key(tag);
                        let k = key_of(seed);
                        let (p, all) = threshold(r.alpha);
                        match r.model {
                            Model::LifeLike { rule, d0 } => (
                                RepGpu { a: rule.birth as u32, b: rule.survive as u32, p, flags: all as u32, key0: k[0], key1: k[1], ..Default::default() },
                                Grid::random(l, d0, seed).to_u32_words(),
                            ),
                            Model::Rps2(m) => {
                                let th = m.thresholds(r.alpha);
                                let rep = if th.v3 {
                                    let flags = all as u32 | (th.pa.1 as u32) << 2 | (th.pb.1 as u32) << 3 | (th.pc.1 as u32) << 4 | 1 << 5;
                                    RepGpu { a: th.pa.0, b: th.pb.0, p, flags, key0: k[0], key1: k[1], pad0: th.pc.0, pad1: 0 }
                                } else {
                                    let flags = all as u32 | (th.wa.1 as u32) << 2 | (th.wb.1 as u32) << 3 | ((m.mods & 7) as u32) << 6 | ((m.mods & rps::MOD_INHERIT != 0) as u32) << 9;
                                    RepGpu { a: th.wa.0, b: th.wb.0, p, flags, key0: k[0], key1: k[1], ..Default::default() }
                                };
                                (
                                    rep,
                                    RpsGrid::random(l, m.init, seed).to_u32_words(),
                                )
                            }
                        }
                    })
                    .collect();
                let mut words = Vec::new();
                let mut rg = Vec::new();
                for (r, w) in parts {
                    rg.push(r);
                    words.extend(w);
                }
                Backend::Gpu(GpuBatch::new(g, l, kind, rg, words))
            }
            None => Backend::Cpu {
                sims: reps
                    .iter()
                    .map(|r| match r.model {
                        Model::LifeLike { rule, d0 } => CpuAny::Bin(CpuSim::new(rule, r.alpha, l, d0, r.key(tag))),
                        Model::Rps2(m) => CpuAny::Rps(RpsSim::new(m, r.alpha, l, r.key(tag))),
                    })
                    .collect(),
                done: vec![false; reps.len()],
                t: 0,
            },
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Backend::Cpu { .. } => "cpu",
            Backend::Gpu(_) => "gpu",
        }
    }

    /// RPS v2: replace replica i's model (birth weights) from the next step on.
    pub fn set_rps2_model(&mut self, i: usize, m: &Rps2, alpha: f64) {
        let th = m.thresholds(alpha);
        assert!(!th.v3, "weight switching is for v2 rules");
        match self {
            Backend::Gpu(b) => b.set_rps2_weights(i, th.wa, th.wb),
            Backend::Cpu { sims, .. } => {
                if let CpuAny::Rps(s) = &mut sims[i] {
                    s.model = *m;
                    s.th = th;
                }
            }
        }
    }

    pub fn finish(&mut self, i: usize) {
        self.set_done(i)
    }

    fn set_done(&mut self, i: usize) {
        match self {
            Backend::Cpu { done, .. } => done[i] = true,
            Backend::Gpu(b) => b.set_done(i),
        }
    }

    pub fn read(&self, i: usize) -> Snap {
        match self {
            Backend::Cpu { sims, .. } => sims[i].snap(),
            Backend::Gpu(b) => {
                let w = b.read(i);
                match b.kind {
                    Kind::Binary => Snap::Bin(Grid::from_u32_words(b.l, &w)),
                    Kind::Rps2 => Snap::Rps(RpsGrid::from_u32_words(b.l, &w)),
                }
            }
        }
    }

    /// counts[j][i] of replica i in state x^{t+j}: [unstable, alive, 0, 0] or [unstable, A, B, C].
    pub fn step_block(&mut self, k: u32) -> Vec<Vec<[u64; 4]>> {
        match self {
            Backend::Gpu(b) => b.step_block(k),
            Backend::Cpu { sims, done, t } => {
                let per_rep: Vec<Vec<[u64; 4]>> = sims
                    .par_iter_mut()
                    .zip(done.par_iter())
                    .map(|(s, &d)| if d { vec![[0; 4]; k as usize] } else { (0..k).map(|_| s.step()).collect() })
                    .collect();
                *t += k;
                (0..k as usize).map(|j| per_rep.iter().map(|v| v[j]).collect()).collect()
            }
        }
    }
}

/// Run all replicas of a batch through their plans.
/// `on_stats(rep, t, counts)` is called for every state x^t, t < n_steps, until absorption.
pub fn drive(be: &mut Backend, plans: &[Plan], mut on_stats: impl FnMut(usize, u32, &[u64; 4]), mut on_event: impl FnMut(Event)) {
    let r = plans.len();
    let mut active = vec![true; r];
    let mut absorbed = vec![false; r];
    let mut next_snap = vec![0usize; r];
    let mut t: u32 = 0;
    loop {
        for i in 0..r {
            if !active[i] {
                continue;
            }
            let sn = &plans[i].snaps;
            while next_snap[i] < sn.len() && sn[next_snap[i]] < t {
                next_snap[i] += 1;
            }
            if next_snap[i] < sn.len() && sn[next_snap[i]] == t {
                on_event(Event::Snap { rep: i, t, snap: be.read(i) });
                next_snap[i] += 1;
            }
            if t >= plans[i].n_steps {
                active[i] = false;
                be.set_done(i);
            }
        }
        if !active.iter().any(|&a| a) {
            break;
        }
        let mut next = u32::MAX;
        for i in (0..r).filter(|&i| active[i]) {
            next = next.min(plans[i].n_steps);
            if let Some(&s) = plans[i].snaps.get(next_snap[i]) {
                next = next.min(s);
            }
        }
        let k = (next - t).clamp(1, MAX_BLOCK);
        let counts = be.step_block(k);
        let mut newly = vec![];
        for (j, row) in counts.iter().enumerate() {
            let tj = t + j as u32;
            for i in 0..r {
                if !active[i] || absorbed[i] || tj >= plans[i].n_steps {
                    continue;
                }
                on_stats(i, tj, &row[i]);
                if row[i][0] == 0 && plans[i].stop_on_absorb {
                    absorbed[i] = true;
                    newly.push((i, tj));
                }
            }
        }
        for (i, ta) in newly {
            active[i] = false;
            be.set_done(i);
            on_event(Event::Absorbed { rep: i, t: ta, snap: be.read(i) });
        }
        t += k;
    }
}

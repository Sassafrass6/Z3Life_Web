//! lifecid: fast alpha-asynchronous Life-like cellular automata (CPU + GPU) with
//! critical-exponent protocols and computable-information-density estimators.
//! Run `lifecid --help` or see README.md.

mod cpu;
mod engine;
mod estimators;
mod gpu;
mod inject;
mod philox;
mod protocols;
mod rps;
mod rule;
mod spread;
mod v5;
mod v5proto;
mod clusters;
mod phases;
mod damage;
mod path;

use clap::{Args, Parser, Subcommand, ValueEnum};
use engine::{Model, Replica};
use estimators::Static;
use rule::Rule;
use serde_json::json;
use std::time::Instant;

#[derive(Parser)]
#[command(name = "lifecid", version, about = "alpha-asynchronous Life-like CA: phase transitions, critical exponents and CID")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum)]
enum BackendSel {
    Auto,
    Cpu,
    Gpu,
}

#[derive(Args, Clone)]
struct Common {
    /// Rules: names (Life, HighLife, Seeds, 2x2, DayNight, ...), B/S strings, or RPS2
    /// (coordination-order rock-paper-scissors v2; give triangle points with --path, --weights or --triangle)
    #[arg(long, default_value = "Life")]
    rules: String,
    /// RPS2: path through the birth-weight triangle, waypoints joined by '>': named points
    /// A, B, C, M_AB, M_BC, M_CA, O or "(wA,wB,wC)", e.g. "M_BC>O>A"
    #[arg(long)]
    path: Option<String>,
    /// RPS2: number of equally spaced points along --path
    #[arg(long, default_value_t = 21)]
    npts: usize,
    /// RPS2: explicit points "wA,wB,wC;wA,wB,wC;..."
    #[arg(long)]
    weights: Option<String>,
    /// RPS2: full triangle grid with n divisions ((n+1)(n+2)/2 points)
    #[arg(long)]
    triangle: Option<usize>,
    /// RPS2: initial composition "empty,A,B,C"
    #[arg(long, default_value = "0.4,0.2,0.2,0.2")]
    init: String,
    /// RPS2: start with this live fraction split between A, B, C in proportion to the triangle point
    /// (overrides --init; with +inh this is the only role of w)
    #[arg(long)]
    init_from_w: Option<f64>,
    /// Synchrony rates: list and/or ranges start:stop:step, e.g. "0.90:0.92:0.002,0.95"
    #[arg(long, default_value = "")]
    alphas: String,
    /// RPS2 only, instead of --alphas: alpha set per triangle point from a plane through the
    /// corner values "aA,aB,aC", alpha(w) = wA aA + wB aB + wC aC (every cell of a run shares it)
    #[arg(long)]
    alpha_plane: Option<String>,
    /// Common time scale: tau = time_alpha * steps for every replica (default: tau = alpha * steps)
    #[arg(long)]
    time_alpha: Option<f64>,
    /// Lattice sizes L (multiples of 64; GPU needs multiples of 128, Hilbert-scan CID needs powers of two)
    #[arg(long, default_value = "256")]
    sizes: String,
    /// Seeds: a count n (seeds 0..n-1) or a range a..b
    #[arg(long, default_value = "1")]
    seeds: String,
    /// Initial density (default: 0.5 for Seeds and self-complementary rules, else 0.35)
    #[arg(long)]
    d0: Option<f64>,
    #[arg(long, value_enum, default_value = "auto")]
    backend: BackendSel,
    /// Max cells per batch (all replicas of a batch run simultaneously)
    #[arg(long, default_value_t = 1u64 << 28)]
    max_cells: u64,
    /// Output JSONL file (appended; replicas already present are skipped)
    #[arg(long)]
    out: String,
}

#[derive(Subcommand)]
enum Cmd {
    /// Print the GPU adapter
    Info,
    /// Check that CPU and GPU produce identical trajectories
    Validate,
    /// Throughput of both backends
    Bench {
        #[arg(long, default_value = "256,1024,4096")]
        sizes: String,
        #[arg(long, default_value_t = 0.9)]
        alpha: f64,
    },
    /// TriLife v5: mean type densities at checkpoints over many starts (CPU; compare with analysis/v5_jscheck.mjs)
    /// Phase classification of saved frames: each line of --list is "path wA wB wC" (one byte per cell, l*l);
    /// writes one JSON line per frame with the phases.rs summary under the frame's own weights
    Classify {
        #[arg(long, default_value = "v7.4")]
        rule: String,
        #[arg(long)]
        alpha: f64,
        #[arg(long)]
        l: usize,
        #[arg(long)]
        list: String,
        #[arg(long)]
        out: String,
    },
    V5trace {
        #[arg(long, default_value_t = 64)]
        l: usize,
        #[arg(long)]
        alpha: f64,
        /// attack weights wA,wB,wC
        #[arg(long)]
        w: String,
        #[arg(long, default_value_t = 100)]
        seeds: u64,
        #[arg(long, default_value_t = 100.0)]
        tau_max: f64,
        #[arg(long, default_value_t = 4)]
        checkpoints: usize,
        /// v5, v5.1 (weighted births) or v5.2 (weighted births, plain pincer)
        #[arg(long, default_value = "v5")]
        rule: String,
    },
    /// TriLife v5/v7.x, one seed along a path in (weights, alpha) with every frame saved (see path.rs)
    V5path {
        #[arg(long)]
        seed: u64,
        #[arg(long, default_value_t = 256)]
        l: usize,
        /// number of steps (frames 1..=steps; frame 0 is the initial grid)
        #[arg(long)]
        steps: u32,
        /// alpha(t): "const:A" or "sigmoid:AMAX,T0,TAU" (shifted so alpha(0) = 0)
        #[arg(long)]
        alpha: String,
        /// starting weights "wA,wB,wC" (normalised)
        #[arg(long)]
        w: String,
        /// later weights: "STEP>wA,wB,wC;..." (frames from STEP on)
        #[arg(long, default_value = "")]
        wsched: String,
        #[arg(long, default_value = "v7.4")]
        rule: String,
        #[arg(long)]
        out: String,
    },
    /// TriLife v5/v7.x damage spreading: twin replicas with shared noise, one cell flipped after a burn-in
    /// (see damage.rs); one JSON line per run with D(t), R2(t) and the healing step
    V5damage {
        /// triangle grid with n divisions ((n+1)(n+2)/2 points)
        #[arg(long)]
        triangle: Option<usize>,
        /// explicit points "wA,wB,wC;wA,wB,wC;..."
        #[arg(long)]
        weights: Option<String>,
        #[arg(long)]
        alphas: String,
        #[arg(long, default_value = "8")]
        seeds: String,
        #[arg(long, default_value_t = 256)]
        l: usize,
        /// steps before the flip
        #[arg(long, default_value_t = 2000)]
        burn: u32,
        /// steps after the flip
        #[arg(long, default_value_t = 20000)]
        steps: u32,
        /// compare the twins every this many steps
        #[arg(long, default_value_t = 20)]
        every: u32,
        #[arg(long, default_value = "v7.4")]
        rule: String,
        /// start with every live cell of this species (A = plain asynchronous Life)
        #[arg(long)]
        init_species: Option<String>,
        #[arg(long, default_value_t = 600)]
        max_mb: u64,
        /// override the attack-success probabilities "pA,pB,pC" (default w_S / max w); the birth vote keeps the weights
        #[arg(long)]
        attack_p: Option<String>,
        /// test switch: every random pick (birth-vote tie, neighbour pick, conversion pick) takes the first option
        #[arg(long)]
        det_pick: bool,
        /// patch mode: start both twins from this raw board (L*L bytes), no burn-in
        #[arg(long)]
        init_board: Option<String>,
        /// patch mode: the twin gets a disc of the seed's random soup of this radius at the centre
        #[arg(long, default_value_t = 0.0)]
        patch: f64,
        /// > 0: compare at this many log-spaced steps (each with a partner 2 steps later) instead of every --every
        #[arg(long, default_value_t = 0)]
        log_compares: usize,
        /// stop a pair once the twin's extra activity is 0 at this many consecutive partner compares (0 = never)
        #[arg(long, default_value_t = 0)]
        quiet_stop: usize,
        #[arg(long)]
        out: String,
    },
    /// TriLife v5: whole-triangle alpha sweep (see v5proto.rs)
    V5sweep {
        /// triangle grid with n divisions ((n+1)(n+2)/2 points)
        #[arg(long)]
        triangle: Option<usize>,
        /// explicit points "wA,wB,wC;wA,wB,wC;..."
        #[arg(long)]
        weights: Option<String>,
        /// file with points, one "wA,wB,wC" per line
        #[arg(long)]
        weights_file: Option<String>,
        /// file with individual runs, one "wA,wB,wC,seed" per line (replaces --seeds and the point options)
        #[arg(long)]
        runs_file: Option<String>,
        #[arg(long)]
        alphas: String,
        #[arg(long, default_value = "8")]
        seeds: String,
        #[arg(long, default_value_t = 256)]
        l: usize,
        #[arg(long, default_value_t = 4000.0)]
        tau_max: f64,
        #[arg(long, default_value_t = 40)]
        bins: usize,
        /// log-spaced frames with estimators
        #[arg(long, default_value_t = 8)]
        snaps: usize,
        /// late frames with estimators (+ shuffled nulls) evenly spaced over [est_from tau_max, tau_max]
        #[arg(long, default_value_t = 6)]
        late_snaps: usize,
        #[arg(long, default_value_t = 0.75)]
        est_from: f64,
        /// late window for the density statistics and autocorrelation
        #[arg(long, default_value_t = 0.5)]
        late_from: f64,
        #[arg(long, default_value = "lz77,ctx4,ctx12")]
        est: String,
        #[arg(long)]
        no_shuffle: bool,
        /// max GPU memory per state buffer (MB)
        #[arg(long, default_value_t = 600)]
        max_mb: u64,
        /// binary file for the late density series (appended)
        #[arg(long)]
        series_out: Option<String>,
        /// v5, v5.1 (weighted births) or v5.2 (weighted births, plain pincer)
        #[arg(long, default_value = "v5")]
        rule: String,
        /// stop a run once at most --settle-frac of its cells differ between states this many steps
        /// apart (0 = off)
        #[arg(long, default_value_t = 0)]
        settle_window: u32,
        #[arg(long, default_value_t = 0.1)]
        settle_frac: f64,
        /// stop a run once it is a monoculture (at most one species, no products)
        #[arg(long)]
        stop_mono: bool,
        /// > 0: seed s uses the initial grid of seed s / grid_div and its own noise (0 = both from s)
        #[arg(long, default_value_t = 0)]
        grid_div: u64,
        /// store the phase block map on every classified frame (snapshots, late frames, final)
        #[arg(long)]
        frame_maps: bool,
        /// store the number of changed cells every this many steps (0 = off)
        #[arg(long, default_value_t = 0)]
        act_every: u32,
        /// save the full final frame of every run
        #[arg(long)]
        save_final: bool,
        /// start with one species only (A, B or C): every live cell of the initial grid gets this type
        #[arg(long)]
        init_species: Option<String>,
        /// start with no cells of this species (A, B or C): its initial cells are recoloured as the other two, picked by their weights
        #[arg(long)]
        init_drop: Option<String>,
        /// with --init-drop: split the dropped species' cells 50/50 between the other two (default: by their weights)
        #[arg(long)]
        init_drop_even: bool,
        /// start with two straight walls: live cells in the left half become A, in the right half B (overrides --init-drop)
        #[arg(long)]
        init_halves: bool,
        /// start with a disc: live cells within this radius of the board centre become --init-disc-in, all other
        /// live cells --init-disc-out (0 = off; overrides --init-halves and --init-drop)
        #[arg(long, default_value_t = 0.0)]
        init_disc: f64,
        /// start from this raw board (L*L bytes) instead of the random grid; with --init-disc the disc is the
        /// seed's random soup pasted into it
        #[arg(long)]
        init_board: Option<String>,
        /// species inside the disc (A, B or C)
        #[arg(long, default_value = "A")]
        init_disc_in: String,
        /// species outside the disc (A, B or C)
        #[arg(long, default_value = "B")]
        init_disc_out: String,
        /// track the clusters of one family (A, B or C: the parent with its product) at every settle check
        #[arg(long)]
        track: Option<String>,
        /// tracking interval in steps (default: the settle window)
        #[arg(long, default_value_t = 0)]
        track_every: u32,
        /// directory for the full final frames of runs whose final frame is a coexistence of active and static regions
        /// (default: D:/TriLife/frames/<out dir>_<out stem>, or <out>_frames without D:/TriLife)
        #[arg(long)]
        save_frames: Option<String>,
        /// weight quench: switch every run to these weights "wA,wB,wC" at --switch-tau (+- --switch-jitter per seed)
        #[arg(long)]
        switch_to: Option<String>,
        #[arg(long, default_value_t = 0.0)]
        switch_tau: f64,
        #[arg(long, default_value_t = 0.0)]
        switch_jitter: f64,
        /// alpha quench: at --switch-tau (+- --switch-jitter) every run changes its alpha to this value
        #[arg(long)]
        switch_alpha: Option<f64>,
        /// caged stop: stop a run after this many consecutive settle checks at which every changed cell sees only
        /// its own family within 2 cells, apart from frozen prey (0 = off; needs --settle-window)
        #[arg(long, default_value_t = 0)]
        stop_caged: u32,
        /// reach of the caged test in cells (2 = strict, 1 = direct neighbours only)
        #[arg(long, default_value_t = 2)]
        caged_reach: usize,
        /// caged test: allow frozen prey cells within reach (default strict: no other family at all)
        #[arg(long)]
        caged_prey: bool,
        /// save every snapshot frame, not only final coexistence frames
        #[arg(long)]
        save_all_frames: bool,
        /// > 0: every log-spaced primary snapshot at step t also gets a partner at t + pair_gap (activity maps)
        #[arg(long, default_value_t = 0)]
        pair_gap: u32,
        /// override the attack-success probabilities "pA,pB,pC" (default w_S / max w); the birth vote keeps the weights
        #[arg(long)]
        attack_p: Option<String>,
        /// multi-stage weights: "STEPS:JITTER>wA,wB,wC;STEPS:JITTER>wA,wB,wC;..." = run the current weights for
        /// STEPS +- JITTER steps (uniform per seed and stage), then move to the given weights
        #[arg(long)]
        schedule: Option<String>,
        #[arg(long)]
        out: String,
    },
    /// Quench / decay sweep: binned activity and density, survival, estimator frames
    Sweep {
        #[command(flatten)]
        c: Common,
        /// Run length in updates per cell (tau = alpha * steps)
        #[arg(long, default_value_t = 10000.0)]
        tau_max: f64,
        /// Log-spaced tau bins for chi(tau) and rho(tau)
        #[arg(long, default_value_t = 60)]
        bins: usize,
        /// Log-spaced snapshot times for estimators (0 = none)
        #[arg(long, default_value_t = 15)]
        snaps: usize,
        /// Frames evenly spaced over the late window [late_from * tau_max, tau_max], averaged
        /// into `late_est` (the "final state" value of each estimator)
        #[arg(long, default_value_t = 0)]
        late_snaps: usize,
        #[arg(long, default_value_t = 0.5)]
        late_from: f64,
        /// RPS2: count births, deaths, conversions (B->A), rescues, pincers and kills between each
        /// primary frame and the next step; summed over the late window into `late_events`
        #[arg(long)]
        events: bool,
        /// Count isolated 2x2 blocks (2x2 live cells with all 12 surrounding cells empty) on every
        /// primary frame; averaged over the late window into `late_blocks` (per 1000 cells)
        #[arg(long)]
        blocks: bool,
        /// Static estimators: lz77, ctx4, ctx8, ctx12 (empty for none)
        #[arg(long, default_value = "lz77,ctx12")]
        est: String,
        /// Skip the site-shuffled nulls (R = K / K_shuf)
        #[arg(long)]
        no_shuffle: bool,
        /// Space-time model st9 against the exact rate chi h2(alpha)
        #[arg(long)]
        st: bool,
    },
    /// Stationary fluctuations: chi(t), rho(t) series and windowed estimator series
    Fluct {
        #[command(flatten)]
        c: Common,
        #[arg(long, default_value_t = 5000.0)]
        burn_tau: f64,
        #[arg(long, default_value_t = 40000.0)]
        run_tau: f64,
        /// Record chi and rho every `stride` steps
        #[arg(long, default_value_t = 1)]
        stride: u32,
        /// Estimator window (top-left W x W)
        #[arg(long, default_value_t = 128)]
        window: usize,
        /// Estimator interval in updates per cell
        #[arg(long, default_value_t = 50.0)]
        est_every: f64,
        #[arg(long, default_value = "lz77")]
        est: String,
    },
    /// Coexistence test (RPS v2): after burn-in switch off the births of one species and time its extinction
    Persist {
        #[command(flatten)]
        c: Common,
        #[arg(long, default_value_t = 2000.0)]
        burn_tau: f64,
        #[arg(long, default_value_t = 20000.0)]
        max_tau: f64,
        /// species whose births are switched off, one run each
        #[arg(long, default_value = "A,B,C")]
        drop: String,
    },
    /// Coexistence time with inherited births (--rules RPS2+inh): extinction time of each species
    Coexist {
        #[command(flatten)]
        c: Common,
        #[arg(long, default_value_t = 20000.0)]
        max_tau: f64,
    },
    /// Spreading from a localized seed on an unbounded plane (CPU)
    Spread {
        #[arg(long, default_value = "Seeds")]
        rules: String,
        #[arg(long)]
        alphas: String,
        #[arg(long, default_value_t = 3000)]
        runs: u64,
        #[arg(long, default_value_t = 3000)]
        tau_max: usize,
        #[arg(long, default_value_t = 4)]
        seed_size: usize,
        #[arg(long, default_value_t = 8192)]
        max_box: usize,
        /// Base seed (runs are 0..runs-1 within it)
        #[arg(long, default_value_t = 0)]
        seed: u64,
        #[arg(long)]
        out: String,
    },
    /// Record a movie of one RPS2 run: after burn-in, every `every` steps one frame of L*L bytes
    /// (species 0..3, bit 2 set = FRESH_C). Writes <out>.bin.gz (gzip) and <out>.json (header)
    Record {
        /// birth weights "wA,wB,wC" (normalised)
        #[arg(long)]
        w: String,
        #[arg(long)]
        alpha: f64,
        #[arg(long, default_value_t = 256)]
        l: usize,
        #[arg(long, default_value_t = 0)]
        seed: u64,
        #[arg(long, default_value = "0.4,0.2,0.2,0.2")]
        init: String,
        /// rule version: 2 or 3
        #[arg(long, default_value_t = 2)]
        variant: u8,
        /// burn-in in updates per cell
        #[arg(long, default_value_t = 5000.0)]
        burn_tau: f64,
        #[arg(long, default_value_t = 2000)]
        frames: usize,
        /// steps between frames
        #[arg(long, default_value_t = 1)]
        every: u32,
        #[arg(long)]
        out: String,
    },
    /// One active patch injected into a frozen field of isolated 2x2 blocks (RPS2): survival, size,
    /// spread R^2 and blocks destroyed against time, for each block density (or a recorded frozen frame)
    Inject {
        #[arg(long)]
        w: String,
        #[arg(long)]
        alpha: f64,
        #[arg(long, default_value_t = 256)]
        l: usize,
        #[arg(long, default_value_t = 200)]
        runs: u64,
        /// synthetic block densities per 1000 cells, list/ranges; ignored with --background
        #[arg(long, default_value = "0,1,2,4")]
        blocks: String,
        /// recorded movie header (.json); its last frame is the frozen background
        #[arg(long)]
        background: Option<String>,
        #[arg(long, default_value_t = 3.0)]
        seed_radius: f64,
        #[arg(long, default_value_t = 0.5)]
        seed_density: f64,
        #[arg(long, default_value_t = 2000.0)]
        tau_max: f64,
        #[arg(long)]
        out: String,
    },
    /// Estimators of an L x L image given as raw bytes (0/1), for cross-checks
    Estimate {
        #[arg(long)]
        raw: String,
        #[arg(long)]
        l: usize,
    },
}

/// (weighted births, plain pincer, v7.3 roles, v7.4 G not a parent) for --rule v5 | v5.1 | v5.2 | v7.3 | v7.4
fn v5_rule(rule: &str) -> (bool, bool, bool, bool) {
    match rule.trim() {
        "v5" => (false, false, false, false),
        "v5.1" => (true, false, false, false),
        "v5.2" => (true, true, false, false),
        "v7.3" => (true, true, true, false),
        "v7.4" => (true, true, true, true),
        r if r.starts_with("lab:") => (true, true, true, false),
        r => panic!("--rule must be v5, v5.1, v5.2, v7.3, v7.4 or lab:<switches> (decay 0), got {r}"),
    }
}

fn parse_list_f64(s: &str) -> Vec<f64> {
    let mut v = vec![];
    for item in s.split(',').map(str::trim).filter(|x| !x.is_empty()) {
        let parts: Vec<&str> = item.split(':').collect();
        match parts.len() {
            1 => v.push(item.parse().expect("number")),
            3 => {
                let (a, b, st): (f64, f64, f64) = (parts[0].parse().unwrap(), parts[1].parse().unwrap(), parts[2].parse().unwrap());
                let n = ((b - a) / st + 1e-9).floor() as i64;
                for k in 0..=n {
                    // round to 1e-9 so that 0.1 + 3 * 0.1 prints as 0.4
                    v.push(((a + k as f64 * st) * 1e9).round() / 1e9);
                }
            }
            _ => panic!("bad range '{item}' (use start:stop:step)"),
        }
    }
    v
}

fn parse_seeds(s: &str) -> Vec<u64> {
    if let Some((a, b)) = s.split_once("..") {
        (a.parse().unwrap()..b.parse().unwrap()).collect()
    } else {
        (0..s.parse::<u64>().unwrap()).collect()
    }
}

fn default_d0(r: &Rule) -> f64 {
    let comp = Rule { birth: (!r.survive.reverse_bits() >> 7) & 0x1FF, survive: (!r.birth.reverse_bits() >> 7) & 0x1FF };
    if r.to_string() == "B2/S" || comp == *r { 0.5 } else { 0.35 }
}

fn triangle_points(c: &Common) -> Vec<[f64; 3]> {
    let mut pts = vec![];
    if let Some(p) = &c.path {
        pts.extend(rps::parse_path(p, c.npts).unwrap_or_else(|e| panic!("{e}")));
    }
    if let Some(ws) = &c.weights {
        for item in ws.split(';').map(str::trim).filter(|x| !x.is_empty()) {
            pts.extend(rps::parse_path(item, 1).unwrap_or_else(|e| panic!("{e}")));
        }
    }
    if let Some(n) = c.triangle {
        pts.extend(rps::triangle(n));
    }
    if pts.is_empty() {
        panic!("RPS2 needs triangle points: --path, --weights or --triangle");
    }
    pts
}

fn models(c: &Common) -> Vec<Model> {
    let mut v = vec![];
    for tok in c.rules.split(',').map(str::trim) {
        let tl = tok.to_lowercase();
        let mut parts = tl.split('+');
        let head = parts.next().unwrap_or("");
        if ["rps2", "v2", "rps", "rps3", "v3"].contains(&head) {
            let variant = if head == "rps3" || head == "v3" { 3 } else { 2 };
            let mut mods = 0u8;
            for m in parts {
                mods |= match m {
                    "lp" => rps::MOD_LOOSE,
                    "b2" => rps::MOD_B2,
                    "bc" => rps::MOD_BC,
                    "inh" => rps::MOD_INHERIT,
                    o => panic!("unknown rule modification '+{o}' (use +lp, +b2, +bc, +inh)"),
                };
            }
            assert!(variant == 2 || mods == 0, "modifications apply to RPS2 only");
            let init: Vec<f64> = c.init.split(',').map(|x| x.trim().parse().expect("--init")).collect();
            assert!(init.len() == 4 && (init.iter().sum::<f64>() - 1.0).abs() < 1e-6, "--init needs 4 numbers summing to 1");
            for w in triangle_points(c) {
                // --init-from-w: the start has this live fraction split between A, B, C in proportion to w
                let init = match c.init_from_w { Some(live) => vec![1.0 - live, live * w[0], live * w[1], live * w[2]], None => init.clone() };
                v.push(Model::Rps2(rps::Rps2 { w, init: [init[0], init[1], init[2], init[3]], variant, mods }));
            }
        } else {
            let r = Rule::parse(tok).unwrap_or_else(|e| panic!("{e}"));
            v.push(Model::LifeLike { rule: r, d0: c.d0.unwrap_or_else(|| default_d0(&r)) });
        }
    }
    v
}

fn replicas(c: &Common) -> Vec<Replica> {
    if let Some(pl) = &c.alpha_plane {
        let v: Vec<f64> = pl.split(',').map(|x| x.trim().parse().expect("--alpha-plane aA,aB,aC")).collect();
        assert!(v.len() == 3, "--alpha-plane needs three corner values aA,aB,aC");
        assert!(c.alphas.trim().is_empty(), "give either --alphas or --alpha-plane, not both");
        let sizes: Vec<usize> = c.sizes.split(',').map(|s| s.trim().parse().unwrap()).collect();
        let mut out = vec![];
        for m in models(c) {
            let Model::Rps2(p) = m else { panic!("--alpha-plane applies to RPS2 only") };
            let a = ((p.w[0] * v[0] + p.w[1] * v[1] + p.w[2] * v[2]) * 1e9).round() / 1e9;
            for &l in &sizes {
                for s in parse_seeds(&c.seeds) {
                    out.push(Replica { model: m, alpha: a, l, seed: s, time_alpha: c.time_alpha, alpha_plane: Some([v[0], v[1], v[2]]) });
                }
            }
        }
        return out;
    }
    assert!(!c.alphas.trim().is_empty(), "--alphas is required (or --alpha-plane for RPS2)");
    let alphas = parse_list_f64(&c.alphas);
    let sizes: Vec<usize> = c.sizes.split(',').map(|s| s.trim().parse().unwrap()).collect();
    let seeds = parse_seeds(&c.seeds);
    let mut v = vec![];
    for m in models(c) {
        for &l in &sizes {
            for &a in &alphas {
                for &s in &seeds {
                    v.push(Replica { model: m, alpha: a, l, seed: s, time_alpha: c.time_alpha, alpha_plane: None });
                }
            }
        }
    }
    v
}

fn get_gpu(sel: BackendSel) -> Option<gpu::Gpu> {
    match sel {
        BackendSel::Cpu => None,
        BackendSel::Gpu => Some(gpu::Gpu::new().unwrap_or_else(|e| panic!("GPU requested but unavailable: {e}"))),
        BackendSel::Auto => match gpu::Gpu::new() {
            Ok(g) => Some(g),
            Err(e) => {
                eprintln!("no GPU ({e}); using CPU");
                None
            }
        },
    }
}

fn parse_est(s: &str) -> Vec<Static> {
    s.split(',').map(str::trim).filter(|x| !x.is_empty()).map(|x| Static::parse(x).unwrap_or_else(|e| panic!("{e}"))).collect()
}

fn filter_done(reps: Vec<Replica>, out: &str, protocol: &str) -> Vec<Replica> {
    let done = protocols::done_keys(out, protocol);
    let n0 = reps.len();
    let v: Vec<Replica> = reps.into_iter().filter(|r| !done.contains(&protocols::key_of_rep(r))).collect();
    if v.len() < n0 {
        eprintln!("[{protocol}] {} of {n0} replicas already in {out}; running {}", n0 - v.len(), v.len());
    }
    v
}

fn validate() {
    let g = gpu::Gpu::new().expect("GPU needed for validate");
    println!("GPU: {}", g.name);
    let mut ok = true;
    let init = [0.4, 0.2, 0.2, 0.2];
    let cases: Vec<(String, Model, f64, usize)> = [("Life", 0.911, 128usize), ("Seeds", 0.3953, 256), ("B36/S125", 0.245, 128), ("DayNight", 0.5, 256), ("Life", 1.0, 128), ("B1357/S1357", 0.7, 384)]
        .iter()
        .map(|&(rs, a, l)| (rs.to_string(), Model::LifeLike { rule: Rule::parse(rs).unwrap(), d0: 0.4 }, a, l))
        .chain(
            [([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8, 256usize), ([0.1, 0.45, 0.45], 1.0, 128), ([0.0, 0.5, 0.5], 0.6, 128), ([0.6, 0.0, 0.4], 0.95, 384), ([0.25, 0.75, 0.0], 0.5, 128)]
                .iter()
                .map(|&(w, a, l)| (format!("RPS2{w:.2?}"), Model::Rps2(rps::Rps2 { w, init, variant: 2, mods: 0 }), a, l)),
        )
        .chain(
            [([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8, 256usize), ([0.1, 0.45, 0.45], 1.0, 128), ([0.6, 0.1, 0.3], 0.95, 384), ([0.0, 0.5, 0.5], 0.5, 128)]
                .iter()
                .map(|&(w, a, l)| (format!("RPS3{w:.2?}"), Model::Rps2(rps::Rps2 { w, init, variant: 3, mods: 0 }), a, l)),
        )
        .chain(
            [(rps::MOD_INHERIT, [0.2, 0.5, 0.3], 0.85, 256usize), (rps::MOD_LOOSE, [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.8, 256usize), (rps::MOD_B2, [0.1, 0.45, 0.45], 0.9, 128), (rps::MOD_BC, [0.3, 0.4, 0.3], 1.0, 128), (rps::MOD_B2 | rps::MOD_BC, [0.6, 0.1, 0.3], 0.7, 384)]
                .iter()
                .map(|&(m, w, a, l)| (format!("RPS2{}{w:.2?}", rps::mods_suffix(m)), Model::Rps2(rps::Rps2 { w, init, variant: 2, mods: m }), a, l)),
        )
        .collect();
    for (rs, model, alpha, l) in cases {
        let reps: Vec<Replica> = (0..3).map(|s| Replica { model, alpha, l, seed: s, time_alpha: None, alpha_plane: None }).collect();
        let mut be_g = engine::Backend::new(Some(&g), &reps, 9);
        let mut be_c = engine::Backend::new(None, &reps, 9);
        let mut same = true;
        let mut steps = 0;
        for _ in 0..5 {
            let cg = be_g.step_block(40);
            let cc = be_c.step_block(40);
            steps += 40;
            same &= cg == cc;
        }
        let (engine::Backend::Gpu(bg), engine::Backend::Cpu { sims, .. }) = (&be_g, &be_c) else { unreachable!() };
        let _ = (bg, sims);
        for i in 0..reps.len() {
            same &= be_g.read(i).to_bytes() == be_c.read(i).to_bytes();
            if let (engine::Snap::Rps(a), engine::Snap::Rps(b)) = (be_g.read(i), be_c.read(i)) {
                same &= a.f == b.f;
            }
        }
        let rho = be_c.read(0).populations().iter().sum::<u64>() as f64 / (l * l) as f64;
        println!("{:>24} alpha={alpha:<6} L={l:<4} {steps} steps x 3 replicas: {} (density {rho:.4})", rs, if same { "identical" } else { "MISMATCH" });
        ok &= same;
    }
    println!("{}", if ok { "validate: OK" } else { "validate: FAILED" });
    if !ok {
        std::process::exit(1);
    }
}

fn bench(sizes: &str, alpha: f64) {
    let g = gpu::Gpu::new().ok();
    if let Some(g) = &g {
        println!("GPU: {}", g.name);
    }
    println!("threads: {}", rayon::current_num_threads());
    let life = Model::LifeLike { rule: Rule::parse("Life").unwrap(), d0: 0.35 };
    let rpsm = Model::Rps2(rps::Rps2 { w: [1.0 / 3.0; 3], init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods: 0 });
    for (mname, model) in [("Life", life), ("RPS2@O", rpsm)] {
        for l in sizes.split(',').map(|s| s.trim().parse::<usize>().unwrap()) {
            let nrep = ((1usize << 24) / (l * l)).clamp(1, 256);
            let reps: Vec<Replica> = (0..nrep).map(|s| Replica { model, alpha, l, seed: s as u64, time_alpha: None, alpha_plane: None }).collect();
            let cells = (nrep * l * l) as f64;
            for (name, use_gpu) in [("cpu", false), ("gpu", true)] {
                if use_gpu && g.is_none() {
                    continue;
                }
                let mut be = engine::Backend::new(if use_gpu { g.as_ref() } else { None }, &reps, 3);
                be.step_block(20);
                let k = if use_gpu { 500 } else { 50 };
                let t0 = Instant::now();
                let c = be.step_block(k);
                let dt = t0.elapsed().as_secs_f64();
                let chi = c.last().unwrap()[0][0] as f64 / (l * l) as f64;
                println!(
                    "{mname:<7} {name} L={l:<5} x{nrep:<4} replicas: {:8.2} Gcell-updates/s  ({:.3} ms/step, chi={chi:.4})",
                    cells * k as f64 / dt / 1e9,
                    dt * 1e3 / k as f64
                );
            }
        }
    }
}

fn main() {
    // large frames (L = 512) need deep recursion in the phase classifier: give rayon workers 256 MB stacks
    rayon::ThreadPoolBuilder::new().stack_size(256 << 20).build_global().ok();
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Info => match gpu::Gpu::new() {
            Ok(g) => println!("GPU: {}  (max buffer {} MB)", g.name, g.max_buffer_bytes() >> 20),
            Err(e) => println!("no GPU: {e}"),
        },
        Cmd::Validate => validate(),
        Cmd::Bench { sizes, alpha } => bench(&sizes, alpha),
        Cmd::Classify { rule, alpha, l, list, out } => {
            let (wb, pp, v7, gnv) = v5_rule(&rule);
            let lab = rule.trim().strip_prefix("lab:").map(|x| v5::Lab::parse(x).unwrap_or_else(|e| panic!("{e}")));
            let mut f = std::fs::File::create(&out).expect("out");
            for line in std::fs::read_to_string(&list).expect("list").lines().map(str::trim).filter(|x| !x.is_empty()) {
                let parts: Vec<&str> = line.split_whitespace().collect();
                let w = [parts[1].parse().unwrap(), parts[2].parse().unwrap(), parts[3].parse().unwrap()];
                let raw = std::fs::read(parts[0]).expect("frame");
                assert_eq!(raw.len(), l * l, "frame size");
                let m = v5::V5 { w, weighted_births: wb, plain_pincer: pp, v7, green_no_vote: gnv, lab, ..Default::default() };
                let (ph, coexist) = phases::classify(&raw, l, &m.thresholds(alpha));
                use std::io::Write;
                writeln!(f, "{}", serde_json::json!({"path": parts[0], "w": w, "coexist": coexist, "phase": ph})).unwrap();
            }
            eprintln!("[classify] -> {out}");
        }
        Cmd::V5trace { l, alpha, w, seeds, tau_max, checkpoints, rule } => {
            let v: Vec<f64> = w.split(',').map(|x| x.trim().parse().unwrap()).collect();
            println!("{}", v5proto::trace(l, alpha, [v[0], v[1], v[2]], seeds, tau_max, checkpoints, v5_rule(&rule).0, v5_rule(&rule).1, v5_rule(&rule).2, v5_rule(&rule).3));
        }
        Cmd::V5path { seed, l, steps, alpha, w, wsched, rule, out } => {
            let (wb, pp, v7, gnv) = v5_rule(&rule);
            let model = v5::V5 { weighted_births: wb, plain_pincer: pp, v7, green_no_vote: gnv, ..Default::default() };
            let curve = path::AlphaCurve::parse(&alpha).unwrap_or_else(|e| panic!("{e}"));
            let w0 = path::parse_w(&w).unwrap_or_else(|e| panic!("{e}"));
            let ws = path::parse_wsched(&wsched).unwrap_or_else(|e| panic!("{e}"));
            let meta = json!({"cmd": "v5path", "seed": seed, "L": l, "steps": steps, "alpha": alpha, "w_arg": w, "wsched_arg": wsched,
                              "w0": w0, "wsched": ws.iter().map(|(s, w)| json!({"from_frame": s, "w": w})).collect::<Vec<_>>(),
                              "rule": rule, "density": model.density, "binary": std::env::current_exe().ok().map(|p| p.display().to_string())});
            path::run(model, seed, l, steps, &curve, w0, &ws, meta, &out);
        }
        Cmd::V5damage { triangle, weights, alphas, seeds, l, burn, steps, every, rule, init_species, max_mb, attack_p, det_pick, init_board, patch, log_compares, quiet_stop, out } => {
            let mut pts = vec![];
            if let Some(n) = triangle {
                pts.extend(rps::triangle(n));
            }
            if let Some(ws) = &weights {
                for item in ws.split(';').map(str::trim).filter(|x| !x.is_empty()) {
                    pts.extend(rps::parse_path(item, 1).unwrap_or_else(|e| panic!("{e}")));
                }
            }
            assert!(!pts.is_empty(), "give --triangle or --weights");
            let (wb, pp, v7, gnv) = v5_rule(&rule);
            let model = v5::V5 {
                weighted_births: wb,
                plain_pincer: pp,
                v7,
                green_no_vote: gnv,
                lab: rule.trim().strip_prefix("lab:").map(|s| v5::Lab::parse(s).unwrap_or_else(|e| panic!("{e}"))),
                attack_p: attack_p.as_deref().map(|x| {
                    let v: Vec<f64> = x.split(',').map(|z| z.trim().parse().expect("--attack-p pA,pB,pC")).collect();
                    assert!(v.len() == 3 && v.iter().all(|p| (0.0..=1.0).contains(p)), "--attack-p needs three probabilities in [0, 1]");
                    [v[0], v[1], v[2]]
                }),
                det_pick,
                ..Default::default()
            };
            let isp = match init_species.as_deref().map(str::trim) {
                None => 0,
                Some("A") => 1,
                Some("B") => 2,
                Some("C") => 3,
                Some(x) => panic!("--init-species must be A, B or C, got {x}"),
            };
            let g = gpu::Gpu::new().expect("v5damage needs the GPU");
            let board = init_board.as_deref().map(|f| {
                let b = std::fs::read(f).unwrap_or_else(|e| panic!("--init-board {f}: {e}"));
                assert_eq!(b.len(), l * l, "--init-board must hold L*L bytes");
                std::sync::Arc::new(b)
            });
            let o = damage::DamageOpts { l, burn, steps, every, model, init_species: isp, max_bytes: max_mb << 20, rule: rule.clone(),
                init_board: board, init_board_name: init_board.clone(), patch, log_compares, quiet_stop };
            damage::run(&pts, &parse_list_f64(&alphas), &parse_seeds(&seeds), &g, &o, &out);
        }
        Cmd::V5sweep { triangle, weights, weights_file, runs_file, alphas, seeds, l, tau_max, bins, snaps, late_snaps, est_from, late_from, est, no_shuffle, max_mb, series_out, rule, settle_window, settle_frac, stop_mono, grid_div, frame_maps, act_every, save_final, init_species, init_drop, init_drop_even, init_halves, init_disc, init_board, init_disc_in, init_disc_out, track, track_every, save_frames, switch_to, switch_tau, switch_jitter, switch_alpha, save_all_frames, pair_gap, schedule, stop_caged, caged_reach, caged_prey, attack_p, out } => {
            let mut pts = vec![];
            if let Some(n) = triangle {
                pts.extend(rps::triangle(n));
            }
            if let Some(ws) = &weights {
                for item in ws.split(';').map(str::trim).filter(|x| !x.is_empty()) {
                    pts.extend(rps::parse_path(item, 1).unwrap_or_else(|e| panic!("{e}")));
                }
            }
            if let Some(f) = &weights_file {
                for line in std::fs::read_to_string(f).expect("weights file").lines().map(str::trim).filter(|x| !x.is_empty()) {
                    let v: Vec<f64> = line.split(',').map(|x| x.trim().parse().expect("wA,wB,wC")).collect();
                    pts.push([v[0], v[1], v[2]]);
                }
            }
            let mut seed_list = parse_seeds(&seeds);
            let mut only = None;
            if let Some(f) = &runs_file {
                let mut set = std::collections::HashSet::new();
                let mut sl = std::collections::BTreeSet::new();
                let mut seen: std::collections::HashSet<String> = pts.iter().map(v5proto::wkey).collect();
                for line in std::fs::read_to_string(f).expect("runs file").lines().map(str::trim).filter(|x| !x.is_empty()) {
                    let v: Vec<f64> = line.split(',').map(|x| x.trim().parse().expect("wA,wB,wC,seed")).collect();
                    let w = [v[0], v[1], v[2]];
                    let k = v5proto::wkey(&w);
                    if seen.insert(k.clone()) {
                        pts.push(w);
                    }
                    set.insert((k, v[3] as u64));
                    sl.insert(v[3] as u64);
                }
                seed_list = sl.into_iter().collect();
                only = Some(set);
            }
            assert!(!pts.is_empty(), "give --triangle, --weights, --weights-file or --runs-file");
            let g = gpu::Gpu::new().expect("v5sweep needs the GPU");
            let opts = v5proto::V5SweepOpts {
                l,
                pair_gap,
                tau_max,
                n_bins: bins,
                n_snaps: snaps,
                late_snaps,
                late_from,
                est_from,
                estimators: parse_est(&est),
                shuffle: !no_shuffle,
                max_bytes: max_mb << 20,
                series_out,
                weighted_births: v5_rule(&rule).0,
                plain_pincer: v5_rule(&rule).1,
                v7: v5_rule(&rule).2,
                green_no_vote: v5_rule(&rule).3,
                // symmetry lab: --rule lab:core | lab:v7.3 | lab:v7.4 | lab:PPP,III,LLL,CCC (parent, pincer, liquid,
                // cannibal; digits for A+G, B+P, C+O)
                lab: rule.trim().strip_prefix("lab:").map(|s| v5::Lab::parse(s).unwrap_or_else(|e| panic!("{e}"))),
                settle_window,
                settle_frac,
                stop_mono,
                grid_div,
                frame_maps,
                act_every,
                save_final,
                init_species: match init_species.as_deref().map(str::trim) {
                    None => 0,
                    Some("A") => 1,
                    Some("B") => 2,
                    Some("C") => 3,
                    Some(x) => panic!("--init-species must be A, B or C, got {x}"),
                },
                init_drop: match init_drop.as_deref().map(str::trim) {
                    None => 0,
                    Some("A") => 1,
                    Some("B") => 2,
                    Some("C") => 3,
                    Some(x) => panic!("--init-drop must be A, B or C, got {x}"),
                },
                init_drop_even,
                init_halves,
                init_disc,
                init_board: init_board.as_deref().map(|f| {
                    let b = std::fs::read(f).unwrap_or_else(|e| panic!("--init-board {f}: {e}"));
                    assert_eq!(b.len(), l * l, "--init-board must hold L*L bytes");
                    std::sync::Arc::new(b)
                }),
                init_board_name: init_board.clone(),
                init_disc_in: { let x = &init_disc_in; match x.trim() {
                    "A" => 1u8,
                    "B" => 2,
                    "C" => 3,
                    y => panic!("--init-disc-in/out must be A, B or C, got {y}"),
                } },
                init_disc_out: { let x = &init_disc_out; match x.trim() {
                    "A" => 1u8,
                    "B" => 2,
                    "C" => 3,
                    y => panic!("--init-disc-in/out must be A, B or C, got {y}"),
                } },
                only,
                track: track.as_deref().map(|f| match f.trim() {
                    "A" => 0,
                    "B" => 1,
                    "C" => 2,
                    x => panic!("--track must be A, B or C, got {x}"),
                }),
                track_every,
                // default: coexistence frames go to D:/TriLife/frames/<out dir>_<out stem> (large data lives on D:),
                // or next to the output file if there is no D:/TriLife
                save_frames: Some(save_frames.unwrap_or_else(|| {
                    let p = std::path::Path::new(&out);
                    let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or("run");
                    let dir = p.parent().and_then(|d| d.file_name()).and_then(|s| s.to_str()).unwrap_or("runs");
                    if std::path::Path::new("D:/TriLife").is_dir() { format!("D:/TriLife/frames/{dir}_{stem}") } else { format!("{}_frames", p.with_extension("").display()) }
                }))
                .inspect(|d| std::fs::create_dir_all(d).expect("frames dir")),
                switch_to: switch_to.as_deref().map(|x| {
                    let v: Vec<f64> = x.split(',').map(|y| y.trim().parse().expect("--switch-to wA,wB,wC")).collect();
                    [v[0], v[1], v[2]]
                }),
                switch_tau,
                switch_jitter,
                switch_alpha,
                save_all_frames,
                attack_p: attack_p.as_deref().map(|x| {
                    let v: Vec<f64> = x.split(',').map(|z| z.trim().parse().expect("--attack-p pA,pB,pC")).collect();
                    assert!(v.len() == 3 && v.iter().all(|p| (0.0..=1.0).contains(p)), "--attack-p needs three probabilities in [0, 1]");
                    [v[0], v[1], v[2]]
                }),
                stop_caged,
                caged_reach,
                caged_prey,
                schedule: schedule.as_deref().map(|x| {
                    x.split(';').map(str::trim).filter(|y| !y.is_empty()).map(|item| {
                        let (d, w) = item.split_once('>').expect("--schedule STEPS:JITTER>wA,wB,wC");
                        let (st, j) = d.split_once(':').unwrap_or((d, "0"));
                        let v: Vec<f64> = w.split(',').map(|z| z.trim().parse().expect("weights")).collect();
                        (st.trim().parse().expect("steps"), j.trim().parse().expect("jitter"), [v[0], v[1], v[2]])
                    }).collect()
                }).unwrap_or_default(),
            };
            assert!(opts.track.is_none() || opts.settle_window > 0, "--track needs --settle-window");
            assert!(opts.stop_caged == 0 || opts.settle_window > 0, "--stop-caged needs --settle-window");
            let t0 = Instant::now();
            v5proto::run_sweep(&pts, &parse_list_f64(&alphas), &seed_list, &g, &opts, &out);
            eprintln!("[v5sweep] done in {:.1}s -> {out}", t0.elapsed().as_secs_f64());
        }
        Cmd::Sweep { c, tau_max, bins, snaps, late_snaps, late_from, events, blocks, est, no_shuffle, st } => {
            let reps = filter_done(replicas(&c), &c.out, "sweep");
            if reps.is_empty() {
                return;
            }
            let g = get_gpu(c.backend);
            let opts = protocols::SweepOpts {
                tau_max,
                n_bins: bins,
                n_snaps: snaps,
                late_snaps,
                late_from,
                events,
                blocks,
                est: protocols::EstOpts { estimators: parse_est(&est), shuffle: !no_shuffle, st },
                max_cells: c.max_cells,
            };
            let t0 = Instant::now();
            protocols::run_sweep(&reps, g.as_ref(), &opts, &c.out);
            eprintln!("[sweep] {} replicas in {:.1}s -> {}", reps.len(), t0.elapsed().as_secs_f64(), c.out);
        }
        Cmd::Fluct { c, burn_tau, run_tau, stride, window, est_every, est } => {
            let reps = filter_done(replicas(&c), &c.out, "fluct");
            if reps.is_empty() {
                return;
            }
            let g = get_gpu(c.backend);
            let opts = protocols::FluctOpts {
                burn_tau,
                run_tau,
                stride: stride.max(1),
                window,
                est_every_tau: est_every,
                estimators: parse_est(&est),
                max_cells: c.max_cells,
            };
            let t0 = Instant::now();
            protocols::run_fluct(&reps, g.as_ref(), &opts, &c.out);
            eprintln!("[fluct] {} replicas in {:.1}s -> {}", reps.len(), t0.elapsed().as_secs_f64(), c.out);
        }
        Cmd::Coexist { c, max_tau } => {
            let reps = filter_done(replicas(&c), &c.out, "coexist");
            if reps.is_empty() {
                return;
            }
            let g = get_gpu(c.backend);
            let t0 = Instant::now();
            protocols::run_coexist(&reps, g.as_ref(), max_tau, c.max_cells, &c.out);
            eprintln!("[coexist] {} runs in {:.1}s -> {}", reps.len(), t0.elapsed().as_secs_f64(), c.out);
        }
        Cmd::Persist { c, burn_tau, max_tau, drop } => {
            let drops: Vec<usize> = drop.split(',').map(|x| match x.trim() { "A" | "a" => 0, "B" | "b" => 1, "C" | "c" => 2, o => panic!("bad species {o}") }).collect();
            let done = protocols::done_keys(&c.out, "persist");
            let mut items = vec![];
            for r in replicas(&c) {
                let Model::Rps2(m) = r.model else { panic!("persist needs --rules RPS2") };
                for &x in &drops {
                    if m.w[x] == 0.0 {
                        continue; // nothing to switch off
                    }
                    if !done.contains(&format!("{}|drop={}", protocols::key_of_rep(&r), x)) {
                        items.push((r.clone(), x));
                    }
                }
            }
            let g = get_gpu(c.backend);
            let t0 = Instant::now();
            protocols::run_persist(&items, g.as_ref(), &protocols::PersistOpts { burn_tau, max_tau, max_cells: c.max_cells }, &c.out);
            eprintln!("[persist] {} runs in {:.1}s -> {}", items.len(), t0.elapsed().as_secs_f64(), c.out);
        }
        Cmd::Spread { rules, alphas, runs, tau_max, seed_size, max_box, seed, out } => {
            for rs in rules.split(',') {
                let rule = Rule::parse(rs).unwrap_or_else(|e| panic!("{e}"));
                for alpha in parse_list_f64(&alphas) {
                    let t0 = Instant::now();
                    let base = Replica { model: Model::LifeLike { rule, d0: 0.5 }, alpha, l: 0, seed, time_alpha: None, alpha_plane: None };
                    let r = spread::run_spread(&rule, alpha, runs, tau_max, seed_size, max_box, |k| base.key(0x5EED_0000_0000 + k));
                    let v = json!({
                        "protocol": "spread", "rule": rule.name(), "bs": rule.to_string(), "alpha": alpha,
                        "alpha_eff": philox::effective_prob(alpha), "seed": seed, "seed_size": seed_size,
                        "runs": r.runs, "escaped": r.escaped, "tau_max": tau_max,
                        "surv": r.surv, "N_sum": r.n_sum, "R2_sum": r.r2_sum,
                        "seconds": t0.elapsed().as_secs_f64(),
                    });
                    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&out).unwrap();
                    use std::io::Write;
                    writeln!(f, "{v}").unwrap();
                    eprintln!("[spread] {} alpha={alpha}: {} runs, survivors at tau_max {} ({:.1}s)", rule.name(), r.runs, r.surv[tau_max], t0.elapsed().as_secs_f64());
                }
            }
        }
        Cmd::Record { w, alpha, l, seed, init, variant, burn_tau, frames, every, out } => {
            let wv = rps::parse_path(&format!("({w})"), 1).unwrap_or_else(|e| panic!("{e}"))[0];
            let iv: Vec<f64> = init.split(',').map(|x| x.trim().parse().unwrap()).collect();
            let model = Model::Rps2(rps::Rps2 { w: wv, init: [iv[0], iv[1], iv[2], iv[3]], variant, mods: 0 });
            let rep = Replica { model, alpha, l, seed, time_alpha: None, alpha_plane: None };
            let mut be = engine::Backend::new(None, std::slice::from_ref(&rep), 2);
            let burn = (burn_tau / philox::effective_prob(alpha)).ceil() as u32;
            let mut t = 0u32;
            while t < burn {
                let k = (burn - t).min(1024);
                be.step_block(k);
                t += k;
            }
            // gzip-compressed (frames are mostly empty cells); numpy: np.frombuffer(gzip.open(path).read(), np.uint8)
            let mut f = flate2::write::GzEncoder::new(std::io::BufWriter::new(std::fs::File::create(format!("{out}.bin.gz")).unwrap()), flate2::Compression::new(6));
            use std::io::Write;
            let mut absorbed_at = None;
            let mut written = 0;
            for j in 0..frames {
                let engine::Snap::Rps(g) = be.read(0) else { unreachable!() };
                let mut b = g.to_bytes();
                for r in 0..l {
                    for c in 0..l {
                        if g.f[r * g.w + c / 64] >> (c % 64) & 1 == 1 {
                            b[r * l + c] |= 4;
                        }
                    }
                }
                f.write_all(&b).unwrap();
                written += 1;
                let cnt = be.step_block(every);
                if cnt.iter().any(|c| c[0][0] == 0) {
                    absorbed_at = Some(t + j as u32 * every);
                    break;
                }
            }
            f.finish().unwrap();
            t += written as u32 * every;
            let hdr = json!({"w": wv, "alpha": alpha, "alpha_eff": philox::effective_prob(alpha), "L": l, "seed": seed, "init": iv,
                             "burn_steps": burn, "every_steps": every, "frames": written, "absorbed_step": absorbed_at, "end_step": t,
                             "file": format!("{out}.bin.gz"), "compression": "gzip",
                             "format": "uint8 L*L per frame, row-major; bits 0-1 species (0 empty, 1 A, 2 B, 3 C), bit 2 FRESH_C"});
            std::fs::write(format!("{out}.json"), serde_json::to_string_pretty(&hdr).unwrap()).unwrap();
            eprintln!("[record] {written} frames of {l}x{l} -> {out}.bin.gz{}", absorbed_at.map(|a| format!(" (absorbed at step {a})")).unwrap_or_default());
        }
        Cmd::Inject { w, alpha, l, runs, blocks, background, seed_radius, seed_density, tau_max, out } => {
            let wv = rps::parse_path(&format!("({w})"), 1).unwrap_or_else(|e| panic!("{e}"))[0];
            let model = rps::Rps2 { w: wv, init: [0.4, 0.2, 0.2, 0.2], variant: 2, mods: 0 };
            // checkpoints: log-spaced early, then every 10 updates per cell (so escapes are caught promptly)
            let mut cps: Vec<f64> = protocols::geomspace(1.0, tau_max, 50);
            let mut x = 10.0;
            while x < tau_max {
                cps.push(x);
                x += 10.0;
            }
            cps.sort_by(|a, b| a.partial_cmp(b).unwrap());
            cps.dedup_by(|a, b| (*a - *b).abs() < 0.5);
            let bg = background.as_ref().map(|path| {
                let h: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
                let lb = h["L"].as_u64().unwrap() as usize;
                assert_eq!(lb, l, "background L differs from --l");
                let raw = {
                    use std::io::Read;
                    let mut v = vec![];
                    flate2::read::GzDecoder::new(std::fs::File::open(h["file"].as_str().unwrap()).unwrap()).read_to_end(&mut v).unwrap();
                    v
                };
                let last = &raw[raw.len() - l * l..];
                last.iter().map(|v| v & 3).collect::<Vec<u8>>()
            });
            let dens: Vec<Option<f64>> = if bg.is_some() { vec![None] } else { parse_list_f64(&blocks).into_iter().map(Some).collect() };
            for d in dens {
                let t0 = Instant::now();
                let spec = inject::InjectSpec { model, alpha, l, blocks_per_1000: d, background: bg.clone(), seed_radius, seed_density, tau_max, checkpoints: cps.clone() };
                let res = inject::run_many(&spec, runs, (d.unwrap_or(-1.0) * 1000.0) as i64 as u64);
                let k = cps.len();
                let (mut alive, mut ncell, mut d2, mut still) = (vec![0u64; k], vec![0u64; k], vec![0f64; k], vec![0f64; k]);
                for r in &res {
                    for (q, c) in r.cp.iter().enumerate() {
                        if let Some((n, s2, st)) = c {
                            if *n > 0 {
                                alive[q] += 1;
                                ncell[q] += n;
                                d2[q] += s2;
                                still[q] += if r.n_blocks0 > 0 { *st as f64 / r.n_blocks0 as f64 } else { 1.0 };
                            }
                        }
                    }
                }
                let died = res.iter().filter(|r| r.died_tau.is_some()).count();
                let esc: Vec<f64> = res.iter().filter_map(|r| r.escaped_tau).collect();
                let nb0 = res.iter().map(|r| r.n_blocks0).sum::<u64>() as f64 / res.len() as f64;
                let v = json!({
                    "protocol": "inject", "w": wv, "alpha": alpha, "L": l, "runs": runs, "blocks_per_1000": d,
                    "background": background, "blocks_initial_mean": nb0, "seed_radius": seed_radius, "seed_density": seed_density,
                    "tau": cps, "alive": alive, "cells_sum": ncell, "d2_sum": d2, "blocks_intact_sum": still,
                    "died": died, "escaped": esc.len(), "escape_tau_mean": if esc.is_empty() { None } else { Some(esc.iter().sum::<f64>() / esc.len() as f64) },
                    "seconds": t0.elapsed().as_secs_f64()
                });
                let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&out).unwrap();
                use std::io::Write;
                writeln!(f, "{v}").unwrap();
                eprintln!("[inject] w={wv:.3?} alpha={alpha} blocks={:?}: {runs} runs, {died} died, {} escaped ({:.1}s)", d, esc.len(), t0.elapsed().as_secs_f64());
            }
        }
        Cmd::Estimate { raw, l } => {
            let x = std::fs::read(&raw).expect("read raw");
            assert_eq!(x.len(), l * l, "file must hold L*L bytes");
            let mut m = serde_json::Map::new();
            for e in [Static::Lz77, Static::Ctx4, Static::Ctx8, Static::Ctx12] {
                m.insert(format!("{}_raw", e.name()), json!(e.raw(&x, l)));
                m.insert(e.name().into(), json!(e.normalised(&x, l)));
            }
            let h = estimators::hilbert_flatten(&x, l);
            m.insert("lz77_factors".into(), json!(estimators::lz77_factor_count_u8(&h)));
            println!("{}", serde_json::Value::Object(m));
        }
    }
}

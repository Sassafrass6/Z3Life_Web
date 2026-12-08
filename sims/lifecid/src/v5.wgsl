// TriLife v5 (see v5.rs). One u32 per cell: bits 0-2 type (0 empty, 1 A, 2 B, 3 C, 4 O, 5 P, 6 G),
// bit 3 FRESH_C. Layout [replica][row][col]. Two entry points per step: flags_main (product survival
// flags from the grid at the start of the step), then step_main. Same arithmetic and Philox words as
// v5.rs, so trajectories are bit-identical to the CPU engine.

struct Rep {
    alpha: u32,
    pa: u32,
    pb: u32,
    pc: u32,
    flags: u32,   // bit0 alpha = 1, bit1 done, bit2 pA = 1, bit3 pB = 1, bit4 pC = 1, bit5 v5.1 vote, bit6 v5.2 plain pincer, bit7 v7.3 support and uniform conversion pick, bit8 deterministic picks
    key0: u32,
    key1: u32,
    prod: u32,    // lo | hi << 8 | kill << 16
    vote: u32,    // v5.1 birth table, 3 bits per folded parent composition (flags bit 5)
    vote2: u32,   // vote tables for 2 (bits 0-17) and 1 (bits 18-26) parents
    lab: u32,     // per family f (0 A+G, 1 B+P, 2 C+O): bit f product is a parent, bit 3+f attack by pincer, bit 6+f cannibalism always
    prange: u32,  // product survival range lo | hi << 4 of family f in bits 8f..8f+7
    cann_a: u32,  // cannibalism thresholds per family
    cann_b: u32,
    cann_c: u32,
};

struct StepP {
    t: u32,
    slot: u32,
    pad0: u32,
    pad1: u32,
};

struct Global {
    l: u32,
    r: u32,
    cpr: u32,
    nwg_x: u32,
};

@group(0) @binding(0) var<storage, read> src: array<u32>;
@group(0) @binding(1) var<storage, read_write> dst: array<u32>;
@group(0) @binding(2) var<storage, read_write> flg: array<u32>;
@group(0) @binding(3) var<storage, read> reps: array<Rep>;
@group(0) @binding(4) var<storage, read_write> counts: array<atomic<u32>>;
@group(0) @binding(5) var<uniform> sp: StepP;
@group(0) @binding(6) var<uniform> g: Global;

var<workgroup> wg: array<atomic<u32>, 8>;

const STREAM: u32 = 0x56350000u;
// indexed by type
const PARENT = array<u32, 7>(0u, 0u, 0u, 0u, 3u, 2u, 1u);
const KILL1 = array<u32, 7>(0u, 0u, 0u, 0u, 1u, 3u, 2u);
const KILL2 = array<u32, 7>(0u, 0u, 0u, 0u, 6u, 4u, 5u);
const REVERTER = array<u32, 7>(0u, 0u, 0u, 0u, 5u, 6u, 4u);
const SURV_PROD = array<u32, 4>(0u, 5u, 4u, 6u);
const OWN_PROD = array<u32, 4>(0u, 6u, 5u, 4u);

fn mulhilo(a: u32, b: u32) -> vec2<u32> {
    let a0 = a & 0xffffu;
    let a1 = a >> 16u;
    let b0 = b & 0xffffu;
    let b1 = b >> 16u;
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 16u) + (p01 & 0xffffu) + (p10 & 0xffffu);
    let hi = p11 + (p01 >> 16u) + (p10 >> 16u) + (mid >> 16u);
    return vec2<u32>(hi, a * b);
}

fn philox(ctr_in: vec4<u32>, key_in: vec2<u32>) -> vec4<u32> {
    var c = ctr_in;
    var k = key_in;
    for (var i = 0u; i < 10u; i = i + 1u) {
        let m0 = mulhilo(0xD2511F53u, c.x);
        let m1 = mulhilo(0xCD9E8D57u, c.z);
        c = vec4<u32>(m1.x ^ c.y ^ k.x, m1.y, m0.x ^ c.w ^ k.y, m0.y);
        k = k + vec2<u32>(0x9E3779B9u, 0xBB67AE85u);
    }
    return c;
}

fn hit(th: u32, all: bool, r: u32) -> bool {
    return all || r < th;
}

// neighbour indices N, S, W, E, NW, SE, NE, SW
fn nbrs(base: u32, cell: u32) -> array<u32, 8> {
    let l = g.l;
    let y = cell / l;
    let x = cell - y * l;
    let ym = base + select(y - 1u, l - 1u, y == 0u) * l;
    let yp = base + select(y + 1u, 0u, y + 1u == l) * l;
    let y0 = base + y * l;
    let xm = select(x - 1u, l - 1u, x == 0u);
    let xp = select(x + 1u, 0u, x + 1u == l);
    return array<u32, 8>(ym + x, yp + x, y0 + xm, y0 + xp, ym + xm, yp + xp, ym + xp, yp + xm);
}

@compute @workgroup_size(256)
fn flags_main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let idx = (wid.y * g.nwg_x + wid.x) * 256u + li;
    if (idx < g.r * g.cpr) {
        let t = src[idx] & 7u;
        var f = 0u;
        if (t > 3u) {
            let rep = idx / g.cpr;
            let base = rep * g.cpr;
            let nb = nbrs(base, idx - base);
            var own = 0u;
            var kil = 0u;
            let par = PARENT[t];
            let k1 = KILL1[t];
            let k2 = KILL2[t];
            for (var k = 0u; k < 8u; k = k + 1u) {
                let v = src[nb[k]] & 7u;
                if (v == par || v == t) { own = own + 1u; }
                if (v == k1 || v == k2) { kil = kil + 1u; }
            }
            let pr = reps[rep].prod;
            let rg = (reps[rep].prange >> (8u * (6u - t))) & 255u;
            let lo = rg & 15u;
            let hi = rg >> 4u;
            let kill = (pr >> 16u) & 255u;
            f = select(0u, 1u, own >= lo && own <= hi && kil < kill);
        }
        flg[idx] = f;
    }
}

@compute @workgroup_size(256)
fn step_main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    if (li < 8u) {
        atomicStore(&wg[li], 0u);
    }
    workgroupBarrier();
    let first = (wid.y * g.nwg_x + wid.x) * 256u;
    let idx = first + li;
    let total = g.r * g.cpr;
    var c_uns = 0u;
    var c_chg = 0u;
    var s = 0u;
    var count_me = false;
    if (idx < total) {
        let rep = idx / g.cpr;
        let base = rep * g.cpr;
        let cell = idx - base;
        let rp = reps[rep];
        let v0 = src[idx];
        s = v0 & 7u;
        if ((rp.flags & 2u) != 0u) {
            dst[idx] = v0;
        } else {
            count_me = true;
            let nb = nbrs(base, cell);
            var cnt = array<u32, 7>(0u, 0u, 0u, 0u, 0u, 0u, 0u);
            var nv = array<u32, 8>();
            for (var k = 0u; k < 8u; k = k + 1u) {
                let v = src[nb[k]];
                nv[k] = v;
                cnt[v & 7u] = cnt[v & 7u] + 1u;
            }
            let live = 8u - cnt[0];
            let r = philox(vec4<u32>(cell, sp.t, STREAM, 0u), vec2<u32>(rp.key0, rp.key1));
            let selected = hit(rp.alpha, (rp.flags & 1u) != 0u, r.x);
            let ry = select(r.y, 0u, (rp.flags & 256u) != 0u);   // bit8: deterministic picks (test switch)
            var q = 0u;
            var unstable = false;
            if (s > 3u) {
                let rev = REVERTER[s];
                var reverted = false;
                for (var k = 0u; k < 8u; k = k + 1u) {
                    if ((nv[k] & 7u) == rev && flg[nb[k]] == 1u) { reverted = true; }
                }
                if (reverted) {
                    q = PARENT[s];
                } else if (flg[idx] == 1u) {
                    q = s;
                } else {
                    q = 0u;
                }
                unstable = q != s;
            } else if (s == 0u) {
                // inherited birth, products folded into their parent species when their family's parent bit is set
                let pm = rp.lab & 7u;
                let fa = cnt[1] + select(0u, cnt[6], (pm & 1u) != 0u);
                let fb = cnt[2] + select(0u, cnt[5], (pm & 2u) != 0u);
                let fc = cnt[3] + select(0u, cnt[4], (pm & 4u) != 0u);
                let np = fa + fb + fc;
                unstable = live == 3u && np > 0u;
                if (live == 3u) {
                    var vset = 0u;
                    if ((rp.flags & 32u) != 0u) {
                        if (np == 3u) {
                            var cst = array<u32, 4>(0u, 4u, 7u, 9u);
                            let ci = cst[fa] + fb;
                            vset = (rp.vote >> (3u * ci)) & 7u;
                        } else if (np == 2u) {
                            var cs2 = array<u32, 3>(0u, 3u, 5u);
                            vset = (rp.vote2 >> (3u * (cs2[fa] + fb))) & 7u;
                        } else if (np == 1u) {
                            vset = (rp.vote2 >> (18u + 3u * (fa * 2u + fb))) & 7u;
                        }
                    }
                    if (np == 0u) {
                        q = 0u;
                    } else if (vset != 0u) {
                        var pk = mulhilo(ry, countOneBits(vset)).x;
                        var got = false;
                        for (var t = 0u; t < 3u; t = t + 1u) {
                            if (!got && ((vset >> t) & 1u) == 1u) {
                                if (pk == 0u) { q = t + 1u; got = true; } else { pk = pk - 1u; }
                            }
                        }
                    } else if (fa >= 2u) {
                        q = 1u;
                    } else if (fb >= 2u) {
                        q = 2u;
                    } else if (fc >= 2u) {
                        q = 3u;
                    } else {
                        var pick = mulhilo(ry, np).x;
                        var done = false;
                        for (var k = 0u; k < 8u; k = k + 1u) {
                            let v = nv[k] & 7u;
                            if (!done && v != 0u && !(v > 3u && ((pm >> (6u - v)) & 1u) == 0u)) {
                                if (pick == 0u) {
                                    q = select(v, PARENT[v], v > 3u);
                                    done = true;
                                } else {
                                    pick = pick - 1u;
                                }
                            }
                        }
                    }
                }
            } else {
                var p = 0u;
                let v7 = (rp.flags & 128u) != 0u;
                let support = v7 && cnt[OWN_PROD[s]] > 0u;
                if (live == 2u || live == 3u || (support && live == 4u)) { p = s; }
                var can = p != s;
                var cond = false;
                var th = 0u;
                var all = false;
                var prod = 0u;
                // the attacker of s: B by A (family 0), C by B (1), A by C (2)
                var fa_ = 2u;
                var att = 3u;
                if (s == 2u) {
                    fa_ = 0u; att = 1u; th = rp.pa; all = (rp.flags & 4u) != 0u; prod = 6u;
                } else if (s == 3u) {
                    fa_ = 1u; att = 2u; th = rp.pb; all = (rp.flags & 8u) != 0u; prod = 5u;
                } else {
                    th = rp.pc; all = (rp.flags & 16u) != 0u; prod = 4u;
                }
                if (((rp.lab >> (3u + fa_)) & 1u) != 0u) {
                    for (var k = 0u; k < 8u; k = k + 2u) {
                        let a = nv[k];
                        let b = nv[k + 1u];
                        if ((rp.flags & 64u) != 0u) {
                            if ((a & 7u) == att && (b & 7u) == att) { cond = true; }
                        } else if (((a & 8u) != 0u && (b & 7u) == 3u) || ((b & 8u) != 0u && (a & 7u) == 3u)) { cond = true; }
                    }
                } else {
                    cond = cnt[att] >= 3u;
                }
                var c0 = 0u;
                var c1 = 0u;
                var c2 = 0u;
                var kc = 0u;
                if (cond && (all || th > 0u)) {
                    can = true;
                    if (hit(th, all, r.z)) {
                        c0 = prod;
                        kc = 1u;
                    }
                }
                let sp_t = SURV_PROD[s];
                var sn = false;
                for (var k = 0u; k < 8u; k = k + 1u) {
                    if ((nv[k] & 7u) == sp_t && flg[nb[k]] == 1u) { sn = true; }
                }
                if (sn) {
                    can = true;
                    if (kc == 0u) { c0 = sp_t; } else { c1 = sp_t; }
                    kc = kc + 1u;
                }
                if (v7) {
                    // cannibalism: a surviving own product converts the original (v7.3: B only)
                    let fs = s - 1u;
                    let call = ((rp.lab >> (6u + fs)) & 1u) != 0u;
                    var cth = rp.cann_a;
                    if (s == 2u) { cth = rp.cann_b; } else if (s == 3u) { cth = rp.cann_c; }
                    let op = OWN_PROD[s];
                    var pn = false;
                    for (var k = 0u; k < 8u; k = k + 1u) {
                        if ((nv[k] & 7u) == op && flg[nb[k]] == 1u) { pn = true; }
                    }
                    if (pn && (call || cth > 0u)) {
                        can = true;
                        if (hit(cth, call, r.w)) {
                            if (kc == 0u) { c0 = op; } else if (kc == 1u) { c1 = op; } else { c2 = op; }
                            kc = kc + 1u;
                        }
                    }
                }
                if (kc == 0u) {
                    q = p;
                } else if (kc == 1u) {
                    q = c0;
                } else if (v7) {
                    let ix = mulhilo(ry, kc).x;
                    q = select(select(c2, c1, ix == 1u), c0, ix == 0u);
                } else {
                    q = select(c0, c1, (r.w >> 31u) == 1u);
                }
                unstable = can;
            }
            if (selected) {
                dst[idx] = q | select(0u, 8u, q == 3u && s != 3u && (rp.flags & 64u) == 0u);
                c_chg = select(0u, 1u, q != s);
            } else {
                dst[idx] = s;
            }
            c_uns = select(0u, 1u, unstable);
        }
    }
    if (count_me) {
        if (c_uns != 0u) { atomicAdd(&wg[0], 1u); }
        if (s != 0u) { atomicAdd(&wg[s], 1u); }
        if (c_chg != 0u) { atomicAdd(&wg[7], 1u); }
    }
    workgroupBarrier();
    if (li < 8u && first < total) {
        let rep0 = first / g.cpr;
        let v = atomicLoad(&wg[li]);
        if (v != 0u) {
            atomicAdd(&counts[(sp.slot * g.r + rep0) * 8u + li], v);
        }
    }
}

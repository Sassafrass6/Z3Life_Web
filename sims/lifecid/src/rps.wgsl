// Coordination-order RPS v2 on a Life body (see rps.rs). State: vec4 per 32-cell word =
// (A, B, C, FRESH_C) planes; layout [replica][row][word]. Same arithmetic and Philox streams
// as rps.rs, so trajectories are identical to the CPU engine.

struct Rep {
    wa: u32,      // threshold P(newborn A)
    wb: u32,      // threshold P(newborn B | not A)
    p: u32,       // threshold P(update)
    flags: u32,   // bit0 alpha = 1, bit1 finished, bit2 wA = 1 (v3: pA = 1), bit3 wB/(wB+wC) = 1 (v3: pB = 1),
                  // bit4 (v3) pC = 1, bit5 rule version 3
    key0: u32,
    key1: u32,
    pad0: u32,    // v3: threshold of pC
    pad1: u32,
};

struct StepP {
    t: u32,
    slot: u32,
    pad0: u32,
    pad1: u32,
};

struct Global {
    l: u32,
    w: u32,
    r: u32,
    words_per_rep: u32,
    nwg_x: u32,
    pad0: u32,
    pad1: u32,
    pad2: u32,
};

@group(0) @binding(0) var<storage, read> src: array<vec4<u32>>;
@group(0) @binding(1) var<storage, read_write> dst: array<vec4<u32>>;
@group(0) @binding(2) var<storage, read> reps: array<Rep>;
@group(0) @binding(3) var<storage, read_write> counts: array<atomic<u32>>;
@group(0) @binding(4) var<uniform> sp: StepP;
@group(0) @binding(5) var<uniform> g: Global;

var<workgroup> wg: array<atomic<u32>, 4>;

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

fn bern32s(p: u32, key: vec2<u32>, word: u32, row: u32, t: u32, stream: u32) -> u32 {
    var lt = 0u;
    var und = 0xffffffffu;
    var j = stream << 16u;
    var buf = vec4<u32>(0u);
    var bi = 4u;
    for (var kk = 0u; kk < 32u; kk = kk + 1u) {
        let k = 31u - kk;
        if (bi == 4u) {
            buf = philox(vec4<u32>(word, row, t, j), key);
            j = j + 1u;
            bi = 0u;
        }
        var r = buf.x;
        if (bi == 1u) { r = buf.y; } else if (bi == 2u) { r = buf.z; } else if (bi == 3u) { r = buf.w; }
        bi = bi + 1u;
        if (((p >> k) & 1u) == 1u) {
            lt = lt | (und & ~r);
            und = und & r;
        } else {
            und = und & ~r;
        }
        if (und == 0u) {
            break;
        }
    }
    return lt;
}

fn bmask(p: u32, all: bool, key: vec2<u32>, word: u32, row: u32, t: u32, stream: u32) -> u32 {
    if (all) { return 0xffffffffu; }
    if (p == 0u) { return 0u; }
    return bern32s(p, key, word, row, t, stream);
}

fn add(s: ptr<function, array<u32, 4>>, x: u32) {
    var c = x;
    for (var k = 0u; k < 4u; k = k + 1u) {
        let t = (*s)[k] & c;
        (*s)[k] = (*s)[k] ^ c;
        c = t;
    }
}

fn wsh(c: vec4<u32>, l: vec4<u32>) -> vec4<u32> { return (c << vec4<u32>(1u)) | (l >> vec4<u32>(31u)); }
fn esh(c: vec4<u32>, r: vec4<u32>) -> vec4<u32> { return (c >> vec4<u32>(1u)) | (r << vec4<u32>(31u)); }

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    if (li < 4u) {
        atomicStore(&wg[li], 0u);
    }
    workgroupBarrier();
    let first = (wid.y * g.nwg_x + wid.x) * 256u;
    let idx = first + li;
    let total = g.r * g.words_per_rep;
    var cnt = vec4<u32>(0u);
    if (idx < total) {
        let rep = idx / g.words_per_rep;
        let within = idx - rep * g.words_per_rep;
        let row = within / g.w;
        let i = within - row * g.w;
        let base = rep * g.words_per_rep;
        let ru = select(row - 1u, g.l - 1u, row == 0u);
        let rd = select(row + 1u, 0u, row + 1u == g.l);
        let il = select(i - 1u, g.w - 1u, i == 0u);
        let ir = select(i + 1u, 0u, i + 1u == g.w);
        let bu = base + ru * g.w;
        let bm = base + row * g.w;
        let bd = base + rd * g.w;
        let uc = src[bu + i]; let ul = src[bu + il]; let ur = src[bu + ir];
        let mc = src[bm + i]; let ml = src[bm + il]; let mr = src[bm + ir];
        let dc = src[bd + i]; let dl = src[bd + il]; let dr = src[bd + ir];
        // neighbours N, S, W, E, NW, SE, NE, SW (each a vec4 of planes A, B, C, F)
        var nb = array<vec4<u32>, 8>(uc, dc, wsh(mc, ml), esh(mc, mr), wsh(uc, ul), esh(dc, dr), esh(uc, ur), wsh(dc, dl));
        var sn = array<u32, 4>(0u, 0u, 0u, 0u);
        var sa = array<u32, 4>(0u, 0u, 0u, 0u);
        var sb = array<u32, 4>(0u, 0u, 0u, 0u);
        for (var k = 0u; k < 8u; k = k + 1u) {
            let v = nb[k];
            add(&sn, v.x | v.y | v.z);
            add(&sa, v.x);
            add(&sb, v.y);
        }
        let rp = reps[rep];
        if ((rp.flags & 32u) != 0u) {
            // ---------------- rule version 3: inherited births, attacks with probabilities pA, pB, pC
            let n2v = ~sn[3] & ~sn[2] & sn[1] & ~sn[0];
            let n3v = ~sn[3] & ~sn[2] & sn[1] & sn[0];
            let ga3 = sa[3] | sa[2] | (sa[1] & sa[0]);
            let gb3 = sb[3] | sb[2] | (sb[1] & sb[0]);
            let ga2 = sa[3] | sa[2] | sa[1];
            let gb2 = sb[3] | sb[2] | sb[1];
            let eqa1 = ~sa[3] & ~sa[2] & ~sa[1] & sa[0];
            let eqb1 = ~sb[3] & ~sb[2] & ~sb[1] & sb[0];
            let pin3 = (nb[0].w & nb[1].w) | (nb[2].w & nb[3].w) | (nb[4].w & nb[5].w) | (nb[6].w & nb[7].w);
            let xa = mc.x;
            let xb = mc.y;
            let xc = mc.z;
            let live = xa | xb | xc;
            let sv = n2v | n3v;
            let born = ~live & n3v;
            let rest = born & ~ga2 & ~gb2;
            let tie = rest & eqa1 & eqb1;
            let on_a = select(0u, 0xffffffffu, (rp.flags & 4u) != 0u || rp.wa > 0u);
            let on_b = select(0u, 0xffffffffu, (rp.flags & 8u) != 0u || rp.wb > 0u);
            let on_c = select(0u, 0xffffffffu, (rp.flags & 16u) != 0u || rp.pad0 > 0u);
            let att_b = xb & ga3 & on_a;
            let att_c = xc & gb3 & on_b;
            let att_a = xa & pin3 & on_c;
            let possible = born | (live & ~sv) | att_a | att_b | att_c;
            cnt = vec4<u32>(0u, countOneBits(xa), countOneBits(xb), countOneBits(xc));
            if ((rp.flags & 2u) != 0u || possible == 0u) {
                dst[idx] = vec4<u32>(xa, xb, xc, 0u);
            } else {
                cnt.x = countOneBits(possible);
                let key = vec2<u32>(rp.key0, rp.key1);
                let m = bmask(rp.p, (rp.flags & 1u) != 0u, key, i, row, sp.t, 0u);
                var ta = 0u;
                var tb = 0u;
                if ((tie & m) != 0u) {
                    ta = bmask(1431655765u, false, key, i, row, sp.t, 1u);
                    if ((tie & m & ~ta) != 0u) {
                        tb = bmask(2147483648u, false, key, i, row, sp.t, 2u);
                    }
                }
                var ma = 0u;
                var mb = 0u;
                var mcc = 0u;
                if ((att_b & m) != 0u) { ma = bmask(rp.wa, (rp.flags & 4u) != 0u, key, i, row, sp.t, 3u); }
                if ((att_c & m) != 0u) { mb = bmask(rp.wb, (rp.flags & 8u) != 0u, key, i, row, sp.t, 4u); }
                if ((att_a & m) != 0u) { mcc = bmask(rp.pad0, (rp.flags & 16u) != 0u, key, i, row, sp.t, 5u); }
                let conv_b = att_b & ma;
                let kill_c = att_c & mb;
                let conv_a = att_a & mcc;
                let pa = (xa & sv & ~conv_a) | conv_b | (born & ga2) | (tie & ta);
                let pb = (xb & sv & ~conv_b) | (born & ~ga2 & gb2) | (tie & ~ta & tb);
                let pc = (xc & sv & ~kill_c) | conv_a | (rest & ~tie) | (tie & ~ta & ~tb);
                let na = (xa & ~m) | (pa & m);
                let nbb = (xb & ~m) | (pb & m);
                let nc = (xc & ~m) | (pc & m);
                dst[idx] = vec4<u32>(na, nbb, nc, nc & ~xc);
            }
            if ((rp.flags & 2u) != 0u) {
                cnt.x = 0u;
            }
        } else {
        let n2 = ~sn[3] & ~sn[2] & sn[1] & ~sn[0];
        let n3 = ~sn[3] & ~sn[2] & sn[1] & sn[0];
        let ga = sa[3] | sa[2] | (sa[1] & sa[0]);
        // rule modifications (flags bit 6 loose pincer, bit 7 B attacks with >= 2 B, bit 8 B converts C)
        var gb = sb[3] | sb[2] | (sb[1] & sb[0]);
        if ((rp.flags & 128u) != 0u) { gb = sb[3] | sb[2] | sb[1]; }
        var pin = (nb[0].w & nb[1].w) | (nb[2].w & nb[3].w) | (nb[4].w & nb[5].w) | (nb[6].w & nb[7].w);
        if ((rp.flags & 64u) != 0u) {
            pin = (nb[0].w & nb[1].z) | (nb[1].w & nb[0].z) | (nb[2].w & nb[3].z) | (nb[3].w & nb[2].z)
                | (nb[4].w & nb[5].z) | (nb[5].w & nb[4].z) | (nb[6].w & nb[7].z) | (nb[7].w & nb[6].z);
        }
        let xa = mc.x;
        let xb = mc.y;
        let xc = mc.z;
        let live = xa | xb | xc;
        let s = n2 | n3;
        let born = ~live & n3;
        let da = (xa & s & ~pin) | (xb & ga);
        var db = xb & s & ~ga;
        if ((rp.flags & 256u) != 0u) { db = db | (xc & gb); }
        let dcp = (xc & s & ~gb) | (xa & pin);
        let u = born | (da ^ xa) | (db ^ xb) | (dcp ^ xc);
        cnt = vec4<u32>(0u, countOneBits(xa), countOneBits(xb), countOneBits(xc));
        if ((rp.flags & 2u) != 0u || u == 0u) {
            dst[idx] = vec4<u32>(xa, xb, xc, 0u);
        } else {
            cnt.x = countOneBits(u);
            let key = vec2<u32>(rp.key0, rp.key1);
            let m = bmask(rp.p, (rp.flags & 1u) != 0u, key, i, row, sp.t, 0u);
            let bmk = born & m;
            var pa = 0u;
            var pb = 0u;
            var pc = 0u;
            if ((rp.flags & 512u) != 0u) {
                // inherited births: parents' majority, 1-1-1 tie uniform (streams 1, 2 as in v3)
                let ga2 = sa[3] | sa[2] | sa[1];
                let gb2 = sb[3] | sb[2] | sb[1];
                let rest = born & ~ga2 & ~gb2;
                let tie = rest & (~sa[3] & ~sa[2] & ~sa[1] & sa[0]) & (~sb[3] & ~sb[2] & ~sb[1] & sb[0]);
                let tm = tie & m;
                var ta = 0u;
                var tb = 0u;
                if (tm != 0u) {
                    ta = bmask(1431655765u, false, key, i, row, sp.t, 1u);
                    if ((tm & ~ta) != 0u) {
                        tb = bmask(2147483648u, false, key, i, row, sp.t, 2u);
                    }
                }
                pa = da | (born & ga2) | (tm & ta);
                pb = db | (born & ~ga2 & gb2) | (tm & ~ta & tb);
                pc = dcp | (rest & ~tie) | (tm & ~ta & ~tb);
            } else {
                var ma = 0u;
                var mb = 0u;
                if (bmk != 0u) {
                    ma = bmask(rp.wa, (rp.flags & 4u) != 0u, key, i, row, sp.t, 1u);
                    if ((bmk & ~ma) != 0u) {
                        mb = bmask(rp.wb, (rp.flags & 8u) != 0u, key, i, row, sp.t, 2u);
                    }
                }
                pa = da | (bmk & ma);
                pb = db | (bmk & ~ma & mb);
                pc = dcp | (bmk & ~ma & ~mb);
            }
            let na = (xa & ~m) | (pa & m);
            let nbb = (xb & ~m) | (pb & m);
            let nc = (xc & ~m) | (pc & m);
            dst[idx] = vec4<u32>(na, nbb, nc, nc & ~xc);
        }
        if ((rp.flags & 2u) != 0u) {
            cnt.x = 0u;
        }
        }
    }
    atomicAdd(&wg[0], cnt.x);
    atomicAdd(&wg[1], cnt.y);
    atomicAdd(&wg[2], cnt.z);
    atomicAdd(&wg[3], cnt.w);
    workgroupBarrier();
    if (li == 0u && first < total) {
        let rep0 = first / g.words_per_rep;
        let o = (sp.slot * g.r + rep0) * 4u;
        atomicAdd(&counts[o], atomicLoad(&wg[0]));
        atomicAdd(&counts[o + 1u], atomicLoad(&wg[1]));
        atomicAdd(&counts[o + 2u], atomicLoad(&wg[2]));
        atomicAdd(&counts[o + 3u], atomicLoad(&wg[3]));
    }
}

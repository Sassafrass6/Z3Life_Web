// alpha-asynchronous Life-like step on a batch of L x L tori, 32 cells per u32.
// Word layout: [replica][row][word]; bit j of word i is column 32 i + j.
// Identical arithmetic to cpu.rs, including the Philox4x32-10 update masks.

struct Rep {
    birth: u32,
    survive: u32,
    p: u32,       // update threshold: P(update) = p / 2^32
    flags: u32,   // bit 0: update every cell (alpha = 1); bit 1: replica finished (copy only)
    key0: u32,
    key1: u32,
    pad0: u32,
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
    w: u32,            // u32 words per row
    r: u32,            // replicas
    words_per_rep: u32,
    nwg_x: u32,
    pad0: u32,
    pad1: u32,
    pad2: u32,
};

@group(0) @binding(0) var<storage, read> src: array<u32>;
@group(0) @binding(1) var<storage, read_write> dst: array<u32>;
@group(0) @binding(2) var<storage, read> reps: array<Rep>;
@group(0) @binding(3) var<storage, read_write> counts: array<atomic<u32>>;
@group(0) @binding(4) var<uniform> sp: StepP;
@group(0) @binding(5) var<uniform> g: Global;

var<workgroup> wg_un: atomic<u32>;
var<workgroup> wg_al: atomic<u32>;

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

fn bern32(p: u32, key: vec2<u32>, word: u32, row: u32, t: u32) -> u32 {
    var lt = 0u;
    var und = 0xffffffffu;
    var j = 0u;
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

fn add(s: ptr<function, array<u32, 4>>, x: u32) {
    var c = x;
    for (var k = 0u; k < 4u; k = k + 1u) {
        let t = (*s)[k] & c;
        (*s)[k] = (*s)[k] ^ c;
        c = t;
    }
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    if (li == 0u) {
        atomicStore(&wg_un, 0u);
        atomicStore(&wg_al, 0u);
    }
    workgroupBarrier();
    let first = (wid.y * g.nwg_x + wid.x) * 256u;
    let idx = first + li;
    let total = g.r * g.words_per_rep;
    var un = 0u;
    var al = 0u;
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
        let u_c = src[bu + i]; let u_l = src[bu + il]; let u_r = src[bu + ir];
        let m_c = src[bm + i]; let m_l = src[bm + il]; let m_r = src[bm + ir];
        let d_c = src[bd + i]; let d_l = src[bd + il]; let d_r = src[bd + ir];
        var s = array<u32, 4>(0u, 0u, 0u, 0u);
        add(&s, (u_c << 1u) | (u_l >> 31u));
        add(&s, u_c);
        add(&s, (u_c >> 1u) | (u_r << 31u));
        add(&s, (m_c << 1u) | (m_l >> 31u));
        add(&s, (m_c >> 1u) | (m_r << 31u));
        add(&s, (d_c << 1u) | (d_l >> 31u));
        add(&s, d_c);
        add(&s, (d_c >> 1u) | (d_r << 31u));
        let x = m_c;
        let rp = reps[rep];
        var f = 0u;
        for (var n = 0u; n < 9u; n = n + 1u) {
            let b = (rp.birth >> n) & 1u;
            let sv = (rp.survive >> n) & 1u;
            if (b == 0u && sv == 0u) { continue; }
            var eq = 0xffffffffu;
            for (var k = 0u; k < 4u; k = k + 1u) {
                if (((n >> k) & 1u) == 1u) { eq = eq & s[k]; } else { eq = eq & ~s[k]; }
            }
            var who = 0u;
            if (b == 1u) { who = who | ~x; }
            if (sv == 1u) { who = who | x; }
            f = f | (eq & who);
        }
        let u = f ^ x;
        al = countOneBits(x);
        if ((rp.flags & 2u) != 0u) {
            dst[idx] = x;
        } else {
            un = countOneBits(u);
            var mask = 0u;
            if (u != 0u) {
                if ((rp.flags & 1u) != 0u) {
                    mask = 0xffffffffu;
                } else {
                    mask = bern32(rp.p, vec2<u32>(rp.key0, rp.key1), i, row, sp.t);
                }
            }
            dst[idx] = x ^ (u & mask);
        }
    }
    atomicAdd(&wg_un, un);
    atomicAdd(&wg_al, al);
    workgroupBarrier();
    if (li == 0u && first < total) {
        let rep0 = first / g.words_per_rep;
        let o = (sp.slot * g.r + rep0) * 2u;
        atomicAdd(&counts[o], atomicLoad(&wg_un));
        atomicAdd(&counts[o + 1u], atomicLoad(&wg_al));
    }
}

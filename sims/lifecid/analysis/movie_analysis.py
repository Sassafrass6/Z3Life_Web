"""Block lifetimes and active-patch transport from a recorded RPS2 movie (lifecid record).

  python analysis/movie_analysis.py D:/TriLife/runs/movies/<name>.json [--max-lag 400] [--out result.json]

Per frame (torus):
  * active cells a = cells the v2 rule would change (uses the FRESH_C bit for pincers);
  * isolated blocks = 2x2 live squares whose 12 surrounding cells are empty, with composition.
Blocks: each block position is followed from frame to frame; a block "dies" when that position stops
holding an isolated block (destroyed, or touched by a live cell on its ring). Survival curve
(Kaplan-Meier on blocks born inside the movie), mean survival time (exponential estimate: total
observed time / deaths, all blocks), creation rate per 1000 cells per update.
Patches: connected groups of active cells (8-connected after one 3x3 dilation, periodic). Patches in
consecutive frames are linked when each is the other's largest-overlap partner; a track ends at a merge,
split or death. Mean squared displacement of patch centres against lag, with the local slope
d ln MSD / d ln lag (2 = ballistic, 1 = diffusive), and the velocity autocorrelation.
Times are in updates per cell (frames x every x alpha).
"""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy import ndimage

OFFS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def load(meta_path):
    h = json.load(open(meta_path))
    raw = gzip.open(h["file"]).read() if h.get("compression") == "gzip" else open(h["file"], "rb").read()
    x = np.frombuffer(raw, np.uint8).reshape(-1, h["L"], h["L"])
    return h, x


def nbr(m):
    return sum(np.roll(m, (dr, dc), (0, 1)) for dr, dc in OFFS)


def active(frame):
    s = frame & 3
    f = (frame >> 2) & 1
    A, B, C = (s == 1), (s == 2), (s == 3)
    live = s > 0
    n = nbr(live.astype(np.int8))
    na, nb = nbr(A.astype(np.int8)), nbr(B.astype(np.int8))
    sv = (n == 2) | (n == 3)
    born = ~live & (n == 3)
    # pincer: both opposite neighbours on one axis fresh C (neighbour at offset d is roll by -d)
    F = f.astype(bool)
    sh = lambda dr, dc: np.roll(F, (-dr, -dc), (0, 1))
    pin = (sh(-1, 0) & sh(1, 0)) | (sh(0, -1) & sh(0, 1)) | (sh(-1, -1) & sh(1, 1)) | (sh(-1, 1) & sh(1, -1))
    da = (A & sv & ~pin) | (B & (na >= 3))
    db = B & sv & ~(na >= 3)
    dc = (C & sv & ~(nb >= 3)) | (A & pin)
    return born | (da ^ A) | (db ^ B) | (dc ^ C)


def blocks(frame):
    """Boolean map of isolated-block top-left corners and the block composition code."""
    s = frame & 3
    live = (s > 0).astype(np.int8)
    sh = lambda m, dr, dc: np.roll(m, (-dr, -dc), (0, 1))
    sq = live & sh(live, 0, 1) & sh(live, 1, 0) & sh(live, 1, 1)
    win = sum(sh(live, dr, dc) for dr in range(-1, 3) for dc in range(-1, 3))
    iso = (sq == 1) & (win == 4)
    # composition: number of A and B cells in the block
    A = (s == 1).astype(np.int8)
    B = (s == 2).astype(np.int8)
    na = A + sh(A, 0, 1) + sh(A, 1, 0) + sh(A, 1, 1)
    nb = B + sh(B, 0, 1) + sh(B, 1, 0) + sh(B, 1, 1)
    return iso, na, nb


def periodic_label(mask):
    lab, n = ndimage.label(mask, structure=np.ones((3, 3), int))
    if n == 0:
        return lab, 0
    parent = np.arange(n + 1)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    L = mask.shape[0]
    # wrap-around adjacency (8-connected) across the top/bottom and left/right edges
    pairs = []
    for d in (-1, 0, 1):
        pairs.append((lab[0, :], np.roll(lab[-1, :], d)))
        pairs.append((lab[:, 0], np.roll(lab[:, -1], d)))
    for a, b in pairs:
        m = (a > 0) & (b > 0)
        for i, j in zip(a[m], b[m]):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
    roots = np.array([find(i) for i in range(n + 1)])
    uniq, newid = np.unique(roots, return_inverse=True)
    return newid[lab], len(uniq) - 1


def centroids(lab, n, L):
    """Circular-mean centres of labelled patches on an L x L torus; sizes."""
    rr, cc = np.nonzero(lab)
    ids = lab[rr, cc]
    size = np.bincount(ids, minlength=n + 1).astype(float)
    th_r, th_c = 2 * np.pi * rr / L, 2 * np.pi * cc / L
    out = np.zeros((n + 1, 2))
    for k, th in enumerate((th_r, th_c)):
        cs = np.bincount(ids, np.cos(th), n + 1)
        sn = np.bincount(ids, np.sin(th), n + 1)
        out[:, k] = (np.arctan2(sn, cs) % (2 * np.pi)) * L / (2 * np.pi)
    return out, size


def main():
    p = argparse.ArgumentParser()
    p.add_argument("meta")
    p.add_argument("--max-lag", type=int, default=400, help="max lag in frames for MSD")
    p.add_argument("--min-size", type=int, default=4, help="ignore patches smaller than this (cells, before dilation)")
    p.add_argument("--out")
    a = p.parse_args()
    h, X = load(a.meta)
    L, T = h["L"], X.shape[0]
    dt = h["every_steps"] * h["alpha_eff"]  # updates per cell between frames
    st3 = np.ones((3, 3), bool)
    # ------------------------------------------------------------------ per-frame fields
    chi, nblk, alive_blocks = [], [], []
    labs, cents, sizes = [], [], []
    comp_tot = np.zeros((5, 5))
    births_blk = 0
    prev_iso = None
    open_since = {}
    lifetimes, censored = [], []
    for t in range(T):
        fr = X[t]
        act = active(fr)
        chi.append(float(act.mean()))
        iso, na, nb = blocks(fr)
        nblk.append(int(iso.sum()))
        for i, j in zip(na[iso], nb[iso]):
            comp_tot[i, j] += 1
        # block tracking by position
        pos = set(zip(*np.nonzero(iso)))
        if prev_iso is None:
            for q in pos:
                open_since[q] = (0, True)  # (start frame, left-censored)
        else:
            for q in prev_iso - pos:
                t0, lc = open_since.pop(q)
                lifetimes.append(((t - t0) * dt, lc))
            for q in pos - prev_iso:
                open_since[q] = (t, False)
                births_blk += 1
        prev_iso = pos
        # active patches
        m = ndimage.binary_dilation(act, st3) if act.any() else act
        # periodic dilation fix: dilate the wrapped image too
        m |= np.roll(ndimage.binary_dilation(np.roll(act, (L // 2, L // 2), (0, 1)), st3), (-(L // 2), -(L // 2)), (0, 1))
        lab, n = periodic_label(m)
        c, sz = centroids(np.where(act, lab, 0), n, L)
        labs.append(lab)
        cents.append(c)
        sizes.append(sz)
    for q, (t0, lc) in open_since.items():
        censored.append(((T - 1 - t0) * dt, lc))
    # ------------------------------------------------------------------ block lifetimes
    deaths = len(lifetimes)
    exposure = sum(x for x, _ in lifetimes) + sum(x for x, _ in censored)
    mean_surv = exposure / deaths if deaths else np.nan
    inside = sorted([x for x, lc in lifetimes if not lc])
    cens_in = sorted([x for x, lc in censored if not lc])
    # Kaplan-Meier on blocks born inside the movie
    ev = sorted([(x, 1) for x in inside] + [(x, 0) for x in cens_in])
    S, km_t, km_s, at_risk = 1.0, [0.0], [1.0], len(ev)
    for x, d in ev:
        if d:
            S *= (1 - 1 / at_risk)
            km_t.append(x)
            km_s.append(S)
        at_risk -= 1
    area_time = L * L * T * dt
    # ------------------------------------------------------------------ patch tracks
    tracks = []
    cur = {}  # label at frame t -> track index
    for t in range(T - 1):
        l0, l1 = labs[t], labs[t + 1]
        m = (l0 > 0) & (l1 > 0)
        pairs = np.stack([l0[m], l1[m]], 1)
        best0, best1 = {}, {}
        if len(pairs):
            u, cnt = np.unique(pairs, axis=0, return_counts=True)
            for (i, j), k in zip(u, cnt):
                if k > best0.get(i, (0, 0))[0]:
                    best0[i] = (k, j)
                if k > best1.get(j, (0, 0))[0]:
                    best1[j] = (k, i)
        nxt = {}
        for i, (k, j) in best0.items():
            if best1.get(j, (0, 0))[1] != i:
                continue
            if sizes[t][i] < a.min_size or sizes[t + 1][j] < a.min_size:
                continue
            d = cents[t + 1][j] - cents[t][i]
            d = (d + L / 2) % L - L / 2  # minimal image
            if i in cur:
                tr = cur[i]
                tracks[tr]["steps"].append(d)
            else:
                tracks.append({"t0": t, "steps": [d]})
                tr = len(tracks) - 1
            nxt[j] = tr
        cur = nxt
    maxlag = min(a.max_lag, T - 1)
    msd_sum = np.zeros(maxlag + 1)
    msd_n = np.zeros(maxlag + 1)
    vacf_sum = np.zeros(maxlag + 1)
    for tr in tracks:
        st = np.array(tr["steps"])
        if len(st) < 2:
            continue
        pos = np.vstack([[0, 0], np.cumsum(st, 0)])
        for k in range(1, min(maxlag, len(st)) + 1):
            dd = pos[k:] - pos[:-k]
            msd_sum[k] += (dd ** 2).sum()
            msd_n[k] += len(dd)
        for k in range(0, min(maxlag, len(st) - 1) + 1):
            vacf_sum[k] += (st[k:] * st[:len(st) - k]).sum() if k else (st ** 2).sum()
    lag = np.arange(maxlag + 1)
    msd = np.where(msd_n > 0, msd_sum / np.maximum(msd_n, 1), np.nan)
    tl = lag * dt
    ok = (msd_n >= 50) & (lag > 0)
    slope = np.full(len(lag), np.nan)
    lt, lm = np.log(tl[ok]), np.log(msd[ok])
    for i in range(2, len(lt) - 2):
        slope[np.nonzero(ok)[0][i]] = np.polyfit(lt[i - 2:i + 3], lm[i - 2:i + 3], 1)[0]
    track_len = np.array([len(t["steps"]) for t in tracks])
    res = {"meta": h, "dt": dt, "frames": T,
           "chi_mean": float(np.mean(chi)), "blocks_per_1000": float(np.mean(nblk) * 1000 / L ** 2),
           "block_comp": {f"A{i}B{j}C{4 - i - j}": float(comp_tot[i, j] / T * 1000 / L ** 2) for i in range(5) for j in range(5 - i) if comp_tot[i, j]},
           "block_deaths": deaths, "block_births": births_blk,
           "block_mean_survival": mean_surv,
           "block_creation_per_1000_per_update": births_blk / area_time * 1000,
           "km": {"t": km_t, "S": km_s},
           "patches_per_frame": float(np.mean([len(s) - 1 for s in sizes])),
           "tracks": len(tracks), "track_len_mean_frames": float(track_len.mean()) if len(tracks) else 0,
           "msd": {"t": tl[ok].tolist(), "msd": msd[ok].tolist(), "slope": slope[ok].tolist(), "n": msd_n[ok].tolist()},
           "vacf": (vacf_sum[: maxlag + 1] / max(vacf_sum[0], 1e-12)).tolist()}
    print(f"{Path(a.meta).stem}: frames {T}, dt = {dt:.3f} updates/cell")
    print(f"  activity chi = {res['chi_mean']:.4f}; isolated blocks = {res['blocks_per_1000']:.3f} per 1000 cells")
    print(f"  blocks: {births_blk} born, {deaths} died; mean survival = {mean_surv:.1f} updates per cell; creation {res['block_creation_per_1000_per_update']:.4f} per 1000 cells per update")
    print(f"  patches: {res['patches_per_frame']:.1f} per frame; {len(tracks)} tracks, mean length {res['track_len_mean_frames']:.1f} frames")
    show = [k for k in (1, 2, 5, 10, 20, 50, 100, 200, 400) if k <= maxlag and ok[k]]
    print("  MSD:  lag (upd/cell) " + " ".join(f"{tl[k]:7.1f}" for k in show))
    print("        MSD (cells^2)  " + " ".join(f"{msd[k]:7.1f}" for k in show))
    print("        local slope    " + " ".join(f"{slope[k]:7.2f}" for k in show))
    if a.out:
        def clean(o):
            if isinstance(o, dict):
                return {k: clean(v) for k, v in o.items()}
            if isinstance(o, (list, tuple)):
                return [clean(v) for v in o]
            if isinstance(o, (float, np.floating)):
                return None if not np.isfinite(o) else float(o)
            if isinstance(o, np.integer):
                return int(o)
            return o
        Path(a.out).write_text(json.dumps(clean(res)))


if __name__ == "__main__":
    main()

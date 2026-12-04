"""TriLife v5 stage 1: whole-triangle alpha sweep summary.

  python analysis/v5_sweep.py [runs/v5/sweep.jsonl] [out_dir = viz/v5]   (v5.1: runs/v51/sweep.jsonl viz/v51)
      -> viz/v5/v5_sweep.json  (per alpha, per triangle point: layers aggregated over seeds)
         viz/v5/v5_series.json (seed-mean log-binned density series per point, for the detail panel)
         viz/v5/v5_crops.json  (64x64 final-grid crop of seed 0 per point)

Families: A+G, B+P, C+O (a family that loses both its types cannot return).
Outcome of a run = the set of families alive at tau_max ("ABC", "AB", ..., "-").
Sensitivity (seed-to-seed outcome spread, the chaos measure):
  * outcome entropy over seeds (bits) and the fraction of seeds sharing the modal outcome;
  * sens = rms over the three families of the between-seed sd of the late-window mean family density;
  * sens_ratio = sens / (rms within-run temporal sd of the family densities): ~1/sqrt(n_eff) << 1 for a
    self-averaging state, O(1) or larger when seeds end in different states.
Seeds share initial grids and noise across points (common random numbers), so also
  * nbr_div = mean over seeds and lattice neighbours of |late family composition here - at neighbour|
    for the same seed (how strongly the outcome reacts to a small change of the weights).
"""
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

COLORS = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58],
                   [242, 140, 40], [138, 79, 199], [46, 158, 79]], float)  # empty, A, B, C, O, P, G (main.js)
TYPES = ["A", "B", "C", "O", "P", "G"]
FAM = {"A": (0, 5), "B": (1, 4), "C": (2, 3)}  # indices into the 6-type arrays


def cross(q):
    """Coexistence of unlike phases: the active and static regions differ in their live types (e.g. an A gas in a
    G cage), as opposed to one species' Life gas beside its own ash."""
    if q["kind"] != "coexist":
        return False
    import re
    m = re.match(r"active\[(.*?)\] (?:with|enclosed in) static\[(.*?)\]", q["label"])
    if not m:
        return False
    act = set(m.group(1).replace(" | ", "+").split("+"))
    st = set(m.group(2).split("+"))
    return act != st


def key_w(w):
    return tuple(round(x, 6) for x in w)


def main():
    f = sys.argv[1] if len(sys.argv) > 1 else "runs/v5/sweep.jsonl"
    od = Path(sys.argv[2] if len(sys.argv) > 2 else "viz/v5")
    G = defaultdict(list)
    series = defaultdict(list)
    crops = {}
    edges = None
    src_div = defaultdict(set)  # lattice division of the input file(s) each point came from
    file_div = {}
    for ff in f.split(','):  # several inputs: comma-separated
        mins = [x for l in open(ff) for x in json.loads(l)["w"] if x > 0]
        file_div[ff] = round(1 / min(mins))
    # "final" mode (3rd argument): the inputs are stages of the same runs. A later file's record replaces an earlier
    # one for the same (alpha, w, seed); records of the first file that hit its cap (no stop rule fired) and were not
    # replaced are dropped, so the averages use each run's final state only. Density series come from the first file.
    final = len(sys.argv) > 3 and sys.argv[3] == "final"
    files = f.split(',')
    winner = {}
    if final:
        for fi, ff in enumerate(files):
            for li, l in enumerate(open(ff)):
                r = json.loads(l)
                k = (r["alpha"], key_w(r["w"]), r["seed"])
                capped = r["absorbed_step"] is None and r.get("settled_step") is None and r.get("mono_step") is None
                if fi == 0 and capped:
                    winner.setdefault(k, None)
                else:
                    winner[k] = (fi, li)
    dropped = sum(v is None for v in winner.values())
    for line in ((fi, li, ff, l) for fi, ff in enumerate(files) for li, l in enumerate(open(ff))):
        fi, li, ff, line = line
        r = json.loads(line)
        if r.get("protocol") != "v5sweep":
            continue
        if final and winner.get((r["alpha"], key_w(r["w"]), r["seed"])) != (fi, li):
            if fi == 0 and "tau_edges" in r:
                edges = r["tau_edges"]
                series[(r["alpha"], key_w(r["w"]))].append([r["rho_" + t] for t in TYPES] + [r["chi"]])
            continue
        a, w = r["alpha"], key_w(r["w"])
        src_div[w].add(file_div[ff])
        ls = r.get("late_stats", {})
        fr = np.array(r["final_rho"])
        if ls and r.get("settled_step") is None:
            lm = np.array([ls.get("rho_" + t, {}).get("mean", 0.0) for t in TYPES])
            lsd = np.array([ls.get("rho_" + t, {}).get("sd", 0.0) for t in TYPES])
        else:  # settled early (dense runs with --settle-window) or no late window: the final frame
            lm, lsd = np.array(r["final_rho"]), np.zeros(6)
        stop = r.get("settled_tau") if r.get("settled_tau") is not None else r["absorbed_tau"]
        acf = r.get("late_acf", {})
        le = r.get("late_est", {})
        lb = r.get("late_blocks", {}).get("per_1000", [None] * 6)
        fam_alive = "".join(k for k, (i, j) in FAM.items() if fr[i] + fr[j] > 0) or "-"
        G[(a, w)].append({
            "seed": r["seed"], "lm": lm, "lsd": lsd, "final": fr,
            "frozen": r["absorbed_tau"] is not None, "abs_tau": r["absorbed_tau"],
            "stopped": stop is not None, "stop_tau": stop,
            "chi": ls.get("chi", {}).get("mean"), "act": ls.get("act", {}).get("mean"),
            "outcome": fam_alive, "types_end": int((fr > 0).sum()),
            "fam_ext": r["family_ext_tau"],
            "peak": [acf.get(k, {}).get("peak") for k in ("fam_A", "fam_B", "fam_C", "live")],
            "period": [acf.get(k, {}).get("period_tau") for k in ("fam_A", "fam_B", "fam_C", "live")],
            "K": {e: le.get(e, {}).get("mean") for e in ("lz77", "ctx4", "ctx12")},
            "Ks": {e: le.get(e + "_shuf", {}).get("mean") for e in ("lz77", "ctx4", "ctx12")},
            "blocks": lb,
            "mono_tau": r.get("mono_tau"), "settled_tau": r.get("settled_tau"),
            "phase": r.get("phase"), "frame_file": r.get("frame_file"),
            # order parameter rho_b = active-block area fraction: mean over late frames, else the final frame
            "rho_b": (float(np.mean([f["rho_b"] for f in r.get("frames", []) if f.get("late") and f.get("rho_b") is not None]))
                      if any(f.get("late") and f.get("rho_b") is not None for f in r.get("frames", []))
                      else (r["phase"]["active_frac"] if r.get("phase") else None)),
            "flicker": (r["phase"].get("flicker_frac") if r.get("phase") else None),
            "chi_end": (r["phase"].get("unstable_frac") if r.get("phase") else None),
        })
        if not final or fi == 0:
            edges = r["tau_edges"]
            series[(a, w)].append([r["rho_" + t] for t in TYPES] + [r["chi"]])
        if "crop64" in r:
            import base64
            x = np.frombuffer(base64.b64decode(r["crop64"]), np.uint8) & 7
            crops[(a, w)] = base64.b64encode((x[0::2] | (x[1::2] << 4)).astype(np.uint8).tobytes()).decode()  # two cells per byte
    alphas = sorted({k[0] for k in G})
    pts = sorted({k[1] for k in G}, key=lambda w: (-w[0], -w[1]))
    # lattice division of each point: the coarsest n in (the candidates) on which it lies
    divs = {p: min(src_div[p]) for p in pts}
    n_div = min(divs.values())
    # draw coarse points first, finer ones on top
    pts.sort(key=lambda w: divs[w])
    pidx = {p: i for i, p in enumerate(pts)}

    def fam3(v):
        return np.array([v[i] + v[j] for (i, j) in FAM.values()])

    layers = defaultdict(dict)
    for a in alphas:
        L = defaultdict(lambda: [None] * len(pts))
        for p in pts:
            g = G.get((a, p))
            if not g:
                continue
            i = pidx[p]
            n = len(g)
            lm = np.array([x["lm"] for x in g])
            fams = np.array([fam3(x["lm"]) for x in g])
            famsd = np.array([fam3(x["lsd"]) for x in g])  # approx: sd of a sum <= sum of sds
            mean_rho = lm.mean(0)
            for t, v in zip(TYPES, mean_rho):
                L["rho_" + t][i] = float(v)
            L["live"][i] = float(mean_rho.sum())
            for k, v in zip("ABC", fams.mean(0)):
                L["fam_" + k][i] = float(v)
            # mean colour of the late state (cells of each type, white ground)
            col = (1 - mean_rho.sum()) * COLORS[0] + (mean_rho[:, None] * COLORS[1:]).sum(0)
            L["colour"][i] = [round(float(c), 1) for c in col]
            L["frozen"][i] = float(np.mean([x["frozen"] for x in g]))
            at = [x["abs_tau"] for x in g if x["abs_tau"] is not None]
            L["abs_tau"][i] = float(np.median(at)) if at else None
            for nm in ("chi", "act"):
                vals = [x[nm] for x in g if x[nm] is not None]
                L[nm][i] = float(np.mean(vals)) if vals else None
            L["settled"][i] = float(np.mean([x["stopped"] for x in g]))
            st = [x["stop_tau"] for x in g if x["stop_tau"] is not None]
            L["stop_tau"][i] = float(np.median(st)) if st else None
            L["types_end"][i] = float(np.mean([x["types_end"] for x in g]))
            L["families_end"][i] = float(np.mean([0 if x["outcome"] == "-" else len(x["outcome"]) for x in g]))
            oc = Counter(x["outcome"] for x in g)
            ps = np.array(list(oc.values())) / n
            L["outcome_entropy"][i] = float(-(ps * np.log2(ps)).sum())
            mode, mc = oc.most_common(1)[0]
            L["outcome_mode"][i] = mode
            L["outcome_agree"][i] = mc / n
            L["outcomes"][i] = dict(oc)
            sens = float(np.sqrt(np.mean(fams.std(0) ** 2)))
            within = float(np.sqrt(np.mean(famsd ** 2)))
            L["sens"][i] = sens
            L["sens_ratio"][i] = sens / within if within > 1e-9 else None
            L["sens_rel"][i] = sens / float(fams.mean()) if fams.mean() > 1e-9 else None
            for q, nm in enumerate(("A", "B", "C")):
                ext = [x["fam_ext"][q] for x in g]
                L["ext_" + nm][i] = float(np.mean([e is not None for e in ext]))
            first = [min([e for e in x["fam_ext"] if e is not None], default=None) for x in g]
            fe = [e for e in first if e is not None]
            L["first_ext_tau"][i] = float(np.median(fe)) if len(fe) * 2 > n else None
            pk = [x["peak"][3] or 0.0 for x in g]
            pkf = [max([v for v in x["peak"][:3] if v is not None], default=0.0) for x in g]
            L["osc_peak"][i] = float(np.median(pkf))
            L["osc_live_peak"][i] = float(np.median(pk))
            per = [x["period"][int(np.argmax([v or 0 for v in x["peak"][:3]]))] for x in g if max([v or 0 for v in x["peak"][:3]]) > 0.2]
            L["osc_period"][i] = float(np.median(per)) if len(per) * 2 >= n else None
            L["osc_frac"][i] = len(per) / n
            for e in ("lz77", "ctx4", "ctx12"):
                v = [x["K"][e] for x in g if x["K"][e] is not None]
                L[e][i] = float(np.mean(v)) if v else None
                R = [x["K"][e] / x["Ks"][e] for x in g if x["K"][e] is not None and x["Ks"][e]]
                L["R_" + e][i] = float(np.mean(R)) if R else None
                L["sd_" + e][i] = float(np.std(v)) if v else None
            b = np.array([x["blocks"] for x in g if x["blocks"][0] is not None], float)
            if len(b):
                L["blocks"][i] = float(b[:, 0].mean())
                L["blocks_prod"][i] = float(b[:, 5].mean())
                L["blocks_mixed"][i] = float(b[:, 4].mean())
            L["n"][i] = n
            # how each run ended: frozen (no cell can change), quiet (loose settle rule), mono (one species), cap
            def halt(x):
                if x["abs_tau"] is not None: return "frozen"
                if x["settled_tau"] is not None: return "quiet"
                if x["mono_tau"] is not None: return "mono"
                return "cap"
            hc = Counter(halt(x) for x in g)
            L["halt_mode"][i] = hc.most_common(1)[0][0]
            L["halt_cap"][i] = hc["cap"] / n
            L["halt_mono"][i] = hc["mono"] / n
            ht = [min(t for t in (x["abs_tau"], x["settled_tau"], x["mono_tau"]) if t is not None) for x in g
                  if halt(x) != "cap"]
            L["halt_tau"][i] = float(np.median(ht)) if len(ht) * 2 > n else None
            for nm in ("rho_b", "flicker", "chi_end"):
                vals = [x[nm] for x in g if x[nm] is not None]
                L[nm][i] = float(np.mean(vals)) if vals else None
            rb = [x["rho_b"] for x in g if x["rho_b"] is not None]
            L["rho_b_live"][i] = float(np.mean([v >= 0.02 for v in rb])) if rb else None
            ph = [x["phase"] for x in g if x["phase"]]
            if ph:
                L["ph_coexist"][i] = float(np.mean([q["kind"] == "coexist" for q in ph]))
                L["ph_enclosed"][i] = float(np.mean([bool(q["enclosed"]) for q in ph]))
                L["ph_multi"][i] = float(np.mean([q["kind"] != "static" and q["n_active_phases"] >= 2 for q in ph]))
                L["ph_kind"][i] = Counter("enclosed" if q["enclosed"] else q["kind"] for q in ph).most_common(1)[0][0]
                L["ph_active_frac"][i] = float(np.mean([q["active_frac"] for q in ph]))
                L["ph_cross"][i] = float(np.mean([cross(q) for q in ph]))
                L["ph_cross_enc"][i] = float(np.mean([cross(q) and bool(q["enclosed"]) for q in ph]))
                cl = Counter(q["label"] for q in ph if cross(q))
                L["ph_cross_label"][i] = cl.most_common(1)[0][0] if cl else None
                lc = Counter(q["label"] for q in ph)
                L["ph_labels"][i] = dict(lc)
                L["ph_label"][i] = lc.most_common(1)[0][0]
                L["ph_frames"][i] = sorted({x["frame_file"].replace("\\", "/").split("/")[-1] for x in g if x.get("frame_file")})[:8]
        # neighbour divergence with common random numbers
        nd = [None] * len(pts)
        for p in pts:
            g = {x["seed"]: fam3(x["lm"]) for x in G.get((a, p), [])}
            nd_ = divs[p]
            ia, ib = round(p[0] * nd_), round(p[1] * nd_)
            ds = []
            for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)):
                ja, jb = ia + da, ib + db
                if ja < 0 or jb < 0 or ja + jb > nd_:
                    continue
                q = key_w((ja / nd_, jb / nd_, (nd_ - ja - jb) / nd_))
                h = {x["seed"]: fam3(x["lm"]) for x in G.get((a, q), [])}
                for s, v in g.items():
                    if s in h:
                        ds.append(float(np.abs(v - h[s]).sum()))
            nd[pidx[p]] = float(np.mean(ds)) if ds else None
        L["nbr_div"] = nd
        for k, v in L.items():
            layers[k][str(a)] = v
    out = {"alphas": alphas, "points": [list(p) for p in pts], "n_div": n_div, "divs": [divs[p] for p in pts], "types": TYPES,
           "colors": COLORS.tolist(), "layers": layers,
           "seeds": max(len(v) for v in G.values())}
    od.mkdir(parents=True, exist_ok=True)
    (od / "v5_sweep.json").write_text(json.dumps(out, separators=(",", ":")))
    centres = [math.sqrt(edges[b] * edges[b + 1]) for b in range(len(edges) - 1)]
    ser = {"tau": centres, "data": {}}
    for (a, p), lst in series.items():
        if p not in pidx:
            continue  # every run at this point was dropped (final mode)
        arr = np.array([[[np.nan if v is None else v for v in ch] for ch in s] for s in lst], float)
        m = np.nanmean(arr, 0)
        ser["data"][f"{a}|{pidx[p]}"] = [[None if not np.isfinite(v) else round(float(v), 5) for v in ch] for ch in m]
    (od / "v5_series.json").write_text(json.dumps(ser, separators=(",", ":")))
    # crops split by lattice so each file stays small: v5_crops.json (coarsest), v5_crops_fine.json (the rest)
    (od / "v5_crops.json").write_text(json.dumps({f"{a}|{pidx[p]}": c for (a, p), c in crops.items() if divs[p] == n_div}, separators=(",", ":")))
    fine = {f"{a}|{pidx[p]}": c for (a, p), c in crops.items() if divs[p] != n_div}
    if fine:
        (od / "v5_crops_fine.json").write_text(json.dumps(fine, separators=(",", ":")))
    for a in alphas:
        fz = np.array([v for v in layers["frozen"][str(a)] if v is not None])
        ent = np.array([v for v in layers["outcome_entropy"][str(a)] if v is not None])
        oc = Counter(v for v in layers["outcome_mode"][str(a)] if v)
        print(f"alpha {a}: points {len(fz)}, frozen-in-all {int((fz == 1).sum())}, any-frozen {int((fz > 0).sum())}, "
              f"mean outcome entropy {ent.mean():.2f}, sensitive (H>0.5) {int((ent > 0.5).sum())}, modal outcomes {dict(oc)}")
    if final:
        print(f"final mode: {dropped} first-stage runs dropped (hit the cap, no later stage yet)")
    print(f"-> {od}/v5_sweep.json, v5_series.json, v5_crops.json")


if __name__ == "__main__":
    main()

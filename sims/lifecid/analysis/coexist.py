"""Coexistence times with inherited births (lifecid coexist, rule RPS2+inh).

  python analysis/coexist.py [runs/coexist/stage1.jsonl]     -> viz/coexist/coexist.json + summary

Per (alpha, starting composition w, L): over seeds,
  * T1 = time to the first extinction among the species present at the start (updates per cell);
    runs that reach tau_max without losing a species are censored, runs that freeze count as frozen;
  * median T1 (censored runs counted as > tau_max; the median is reported as censored if half or more are),
    mean of log T1 over runs with an extinction, fraction censored, fraction frozen;
  * which species is lost first (fractions A / B / C) and which species survive at the end;
  * the growth of T1 with lattice size: slope of ln(median T1) against L (exponential growth) and
    against ln L (power law), from the sizes with uncensored medians.
Coexistence class per point: "stable" if the median grows faster than L^2 or is censored at the largest L
while growing, "neutral" for power-law growth with exponent 0.5-2, "unstable" for weaker growth, "frozen" if
most runs freeze first.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def main():
    f = sys.argv[1] if len(sys.argv) > 1 else "runs/coexist/stage1.jsonl"
    G = defaultdict(list)
    for line in open(f):
        r = json.loads(line)
        if r.get("protocol") == "coexist":
            G[(r["alpha"], tuple(round(x, 6) for x in r["w"]), r["L"])].append(r)
    alphas = sorted({k[0] for k in G})
    pts = sorted({k[1] for k in G}, key=lambda w: (-w[0], -w[1]))
    Ls = sorted({k[2] for k in G})
    out = {"alphas": alphas, "points": [list(p) for p in pts], "Ls": Ls, "data": {}}
    for a in alphas:
        for w in pts:
            rec = {}
            meds = {}
            for L in Ls:
                g = G.get((a, w, L))
                if not g:
                    continue
                tmax = g[0]["max_tau"]
                t1 = [r["first_ext_tau"] for r in g]
                fr = [r["froze_tau"] is not None and r["first_ext_tau"] is None for r in g]
                cens = [r["first_ext_tau"] is None and r["froze_tau"] is None for r in g]
                vals = np.array([t if t is not None else np.inf for t in t1])
                vals_sorted = np.sort(vals)
                med = float(np.median(vals_sorted))
                first = [r["first_ext_species"] for r in g if r["first_ext_species"]]
                surv_end = np.mean([[p > 0 for p in r["pops_end"]] for r in g], axis=0)
                live_end = float(np.median([sum(r["pops_end"]) for r in g]))
                rec[str(L)] = {"n": len(g), "median_T1": None if not np.isfinite(med) else med,
                               "median_censored": not np.isfinite(med),
                               "mean_logT1": float(np.mean(np.log(vals[np.isfinite(vals)]))) if np.isfinite(vals).any() else None,
                               "censored": float(np.mean(cens)), "frozen": float(np.mean(fr)),
                               "first_lost": {s: first.count(s) / len(g) for s in "ABC"},
                               "alive_end": surv_end.round(3).tolist(), "live_end": live_end, "species_at_start": g[0]["species_at_start"], "tau_max": tmax}
                meds[L] = med
            # size scaling of the median first-extinction time
            fin = [(L, m) for L, m in meds.items() if np.isfinite(m) and m > 0]
            cls, slope_exp, slope_pow = None, None, None
            if len(fin) >= 2:
                Lf = np.array([x[0] for x in fin], float); Mf = np.log([x[1] for x in fin])
                slope_exp = float(np.polyfit(Lf, Mf, 1)[0])
                slope_pow = float(np.polyfit(np.log(Lf), Mf, 1)[0])
            last = rec.get(str(Ls[-1]), {})
            if last and last["frozen"] >= 0.5:
                cls = "frozen"
            elif last and last["median_censored"] and last["live_end"] < 0.05:
                cls = "ash (sparse debris keeps species)"
            elif last and last["median_censored"]:
                cls = "long-lived (censored at largest L)"
            elif slope_pow is not None:
                cls = "stable-like (faster than L^2)" if slope_pow > 2 else ("neutral-like (L^0.5 to L^2)" if slope_pow >= 0.5 else "unstable (weak growth)")
            rec["growth_exp_per_site"] = slope_exp
            rec["growth_power"] = slope_pow
            rec["class"] = cls
            out["data"][f"{a}|{','.join(f'{x:.6f}' for x in w)}"] = rec
    Path("viz/coexist").mkdir(parents=True, exist_ok=True)
    Path("viz/coexist/coexist.json").write_text(json.dumps(out, separators=(",", ":")))
    # printed overview
    for a in alphas:
        cnt = defaultdict(int)
        for w in pts:
            d = out["data"].get(f"{a}|{','.join(f'{x:.6f}' for x in w)}", {})
            if d.get(str(Ls[0]), {}).get("species_at_start") == 3:
                cnt[d.get("class")] += 1
        cen = np.mean([out["data"][f"{a}|{','.join(f'{x:.6f}' for x in w)}"][str(Ls[-1])]["censored"] for w in pts
                       if str(Ls[-1]) in out["data"][f"{a}|{','.join(f'{x:.6f}' for x in w)}"]])
        print(f"alpha {a}: three-species starts by class: {dict(cnt)}; censored fraction at L={Ls[-1]}: {cen:.2f}")
    print("-> viz/coexist/coexist.json")


if __name__ == "__main__":
    main()

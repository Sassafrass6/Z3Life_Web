"""Alpha scan at a fixed weight point: outcome shares, late activity and halting per alpha and L.
usage: python crit_scan.py D:/TriLife/runs/crit/scan_L*.jsonl"""
import json, sys, collections, re
import numpy as np
rows = collections.defaultdict(list)
for fn in sys.argv[1:]:
    for l in open(fn):
        r = json.loads(l)
        ph = r["phase"]["label"] if isinstance(r["phase"], dict) else str(r["phase"])
        fam = "Cgas" if re.match(r"active\[C\].*static\[C\]$", ph) or ph in ("static[C]",) else \
              "G" if "G" in ph and "C]" not in ph.split("static")[0] and "O+C" not in ph else \
              "O+C" if "O+C" in ph else ph
        fr = r["frames"]; late = [f for f in fr if f["t"] >= 0.5 * fr[-1]["t"]]
        halt = next((r[k] for k in ("mono_step", "settled_step", "absorbed_step") if r[k] is not None), None)
        rows[(r["L"], r["alpha"])].append(dict(ph=ph, fam=fam, chi=np.mean([f["chi"] for f in late]),
                                              rhob=np.mean([f["rho_b"] for f in late]), halt=halt, rC=fr[-1]["rho"][2], rG=fr[-1]["rho"][5]))
for (L, a), v in sorted(rows.items()):
    c = collections.Counter(x["fam"] for x in v)
    top = ", ".join(f"{k} {n}" for k, n in c.most_common(4))
    chi = np.array([x["chi"] for x in v])
    print(f"L {L:4d} a {a:.2f} n {len(v):2d} halted {sum(x['halt'] is not None for x in v):2d}  chi_late {chi.mean():.4f}±{chi.std():.4f}  rho_b {np.mean([x['rhob'] for x in v]):.3f}  | {top}")

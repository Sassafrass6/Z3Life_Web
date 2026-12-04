"""Hysteresis across the A/B composition transition at p = (0.05, 0.05, 1) (configs/hyst_p005.sh).
Per run: m = (rho_A - rho_B)/(rho_A + rho_B) from the frames; m_end = mean over frames in the last 10,000 steps.
Per (L, prepared at, target alpha): share of A-rich runs (m_end > 0), <m>, sd(m), Binder U = 1 - <m^4>/(3 <m^2>^2),
share of runs that changed side after the switch (sign of m at the switch vs m_end). Plot: the two preparation sides
against the target alpha for each L; a gap between them is hysteresis.  usage: python hyst.py out.png [--json out]"""
import glob, json, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = {}
for fn in sorted(glob.glob("D:/TriLife/runs/crit/hyst/L*_from*_to*.jsonl")):
    L, P, A = re.search(r"L(\d+)_from([\d.]+)_to([\d.]+)\.jsonl$", fn).groups()
    rows = []
    for line in open(fn):
        r = json.loads(line)
        fr = sorted(r["frames"], key=lambda f: f["t"]); ts = np.array([f["t"] for f in fr])
        m = np.array([(f["rho"][0] - f["rho"][1]) / max(f["rho"][0] + f["rho"][1], 1e-9) for f in fr])
        sw = r["switch"]["step"]; end = ts[-1]
        late = m[ts >= end - 10000]; m_end = float(late.mean()) if len(late) else float(m[-1])
        m_sw = float(m[np.argmin(abs(ts - sw))])
        alive = r["absorbed_step"] is None and r["mono_step"] is None
        rows.append(dict(m_end=m_end, m_sw=m_sw, alive=alive, m_t=m.round(3).tolist(), t=ts.tolist()))
    R[(int(L), float(P), float(A))] = rows
summ = {}
for k, rows in sorted(R.items()):
    m = np.array([x["m_end"] for x in rows]); flip = np.mean([np.sign(x["m_sw"]) != np.sign(x["m_end"]) for x in rows])
    U = 1 - np.mean(m**4) / (3 * np.mean(m**2) ** 2)
    summ[k] = dict(n=len(m), A_rich=float(np.mean(m > 0)), mean=float(m.mean()), sd=float(m.std()), U=float(U), flip=float(flip),
                   alive=float(np.mean([x["alive"] for x in rows])))
    s = summ[k]
    print(f"L {k[0]:4d} from {k[1]:.2f} to {k[2]:.3f}: n {s['n']} A-rich {s['A_rich']:.2f} <m> {s['mean']:+.2f} sd {s['sd']:.2f} U {s['U']:+.2f} changed side {s['flip']:.2f} alive {s['alive']:.2f}")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5b6369", "xtick.color": "#5b6369", "ytick.color": "#5b6369"})
Ls = sorted({k[0] for k in summ})
fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
st = {(256, 0.84): ("#9cc3ee", "o", "--"), (512, 0.84): ("#1d55a8", "o", "-"), (256, 0.9): ("#f5b38a", "s", "--"), (512, 0.9): ("#d93a3a", "s", "-")}
for L in Ls:
    for P in (0.84, 0.9):
        ks = sorted(k for k in summ if k[0] == L and abs(k[1] - P) < 1e-9)
        if not ks:
            continue
        c, mk, ls = st[(L, P)]; x = [k[2] for k in ks]; lab = f"L = {L}, prepared at {P:.2f}"
        ax[0].plot(x, [summ[k]["A_rich"] for k in ks], marker=mk, ls=ls, color=c, ms=4, label=lab)
        ax[1].errorbar(x, [summ[k]["mean"] for k in ks], yerr=[summ[k]["sd"] / np.sqrt(summ[k]["n"]) for k in ks], marker=mk, ls=ls, color=c, ms=4, label=lab)
        ax[2].plot(x, [summ[k]["U"] for k in ks], marker=mk, ls=ls, color=c, ms=4, label=lab)
ax[0].set_ylabel("share of A-rich runs at the end"); ax[1].set_ylabel("⟨m⟩, m = (A − B)/(A + B)"); ax[2].set_ylabel("Binder cumulant U")
ax[1].axhline(0, color="#c9d0d5", lw=0.8); ax[2].axhline(2 / 3, color="#c9d0d5", lw=0.8); ax[2].axhline(0, color="#c9d0d5", lw=0.8)
for a, t in zip(ax, ("(a) which side wins", "(b) mean composition", "(c) Binder cumulant")):
    a.set_xlabel("target α"); a.set_title(t, loc="left", fontsize=10.5)
ax[0].legend(frameon=False, fontsize=8.5)
fig.suptitle("Hysteresis test at p = (0.05, 0.05, 1): 10,000 steps at α = 0.84 or 0.90, then 30,000 steps at the target α", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)
if "--json" in sys.argv:
    json.dump({f"{k[0]}|{k[1]}|{k[2]}": v for k, v in summ.items()}, open(sys.argv[sys.argv.index("--json") + 1], "w"))

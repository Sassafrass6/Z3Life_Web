"""Tables and figure for the compressor comparison (compare.json)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = json.load(open("compare.json"))
NAMES = ["lz77", "zlib", "bz2", "lzma", "ctx4", "ctx8", "ctx12"]
AC = 0.3953

# ---------------------------------------------------------------- ECA
print("Elementary rules: normalised estimates K (fair coin = 1); 'st' = bits/site given the previous row")
print(f"{'rule':>5} | " + " ".join(f"{n:>6}" for n in NAMES) + " | row st | window: " + " ".join(f"{n:>6}" for n in NAMES))
for e in sorted(R["eca"], key=lambda e: e["rule"]):
    print(f"{e['rule']:>5} | " + " ".join(f"{e['row'][n]:6.3f}" for n in NAMES) + f" | {e['row_st']:6.4f} | "
          + " ".join(f"{e['window'][n]:6.3f}" for n in NAMES))

# ---------------------------------------------------------------- Seeds
S = R["seeds"]
alphas = sorted({r["alpha"] for r in S})
steady = {}
for a in alphas:
    rr = sorted([r for r in S if r["alpha"] == a and "K_shuf" in r and a != 0.391], key=lambda r: r["i"])[-3:]
    if not rr:
        continue
    steady[a] = {n: (np.mean([r["K"][n] for r in rr]), np.mean([r["K"][n] / r["K_shuf"][n] for r in rr])) for n in NAMES}
    steady[a]["chi"] = np.mean([r["chi"] for r in rr])
print("\nSeeds steady state (last 3 frames, t_eff >= 7500): R = K / K(site-shuffled) per estimator")
print(f"{'alpha':>6} {'chi':>6} | " + " ".join(f"{n:>6}" for n in NAMES))
for a, v in steady.items():
    print(f"{a:6.3f} {v['chi']:6.3f} | " + " ".join(f"{v[n][1]:6.3f}" for n in NAMES))
print("\nSeeds steady state: K (tightness: lower = tighter bound on the entropy)")
for a, v in steady.items():
    best = min(NAMES, key=lambda n: v[n][0])
    print(f"{a:6.3f} | " + " ".join(f"{v[n][0]:6.3f}" for n in NAMES) + f"  tightest: {best}")

dyn = [r for r in S if "st9" in r and r["chi"] > 0 and r["t"] < 15000]  # last frame has no following step (pairing artifact)
ratio9 = np.array([r["st9"] / r["st_pred"] for r in dyn])
ratio94 = np.array([r["st9c4"] / r["st_pred"] for r in dyn])
big = np.array([r["chi"] * 512 * 512 > 2000 for r in dyn])
print(f"  (frames with > 2000 unstable cells: mean {ratio9[big].mean():.4f}, range {ratio9[big].min():.4f}-{ratio9[big].max():.4f})")
print(f"\nDynamical entropy: st9 / (chi h2(alpha)) over {len(dyn)} frame pairs: mean {ratio9.mean():.4f}, "
      f"range {ratio9.min():.4f}-{ratio9.max():.4f}; st9+4: mean {ratio94.mean():.4f}")

dec = sorted([r for r in S if r["alpha"] == 0.395 and "K" in r], key=lambda r: r["t"])
t = np.array([r["t"] for r in dec], float)
m = t >= 100
expo = {n: -np.polyfit(np.log(t[m]), np.log([r["K"][n] for r in np.array(dec)[m]]), 1)[0] for n in NAMES}
expoR = {n: -np.polyfit(np.log(t[m]), np.log([r["K"][n] / r["K_shuf"][n] for r in np.array(dec)[m]]), 1)[0] for n in NAMES}
rho_e = -np.polyfit(np.log(t[m]), np.log([r["rho"] for r in np.array(dec)[m]]), 1)[0]
md = m & (t < 15000)
dyn_e = -np.polyfit(np.log(t[md]), np.log([r["st9"] for r in np.array(dec)[md]]), 1)[0]
chi_e = -np.polyfit(np.log(t[m]), np.log([r["chi"] for r in np.array(dec)[m]]), 1)[0]
print(f"\nDecay at alpha = 0.395 (t_eff 100-15000): density {rho_e:.3f}, activity {chi_e:.3f}, dynamical st9 {dyn_e:.3f}")
print("  K decay exponent:   " + " ".join(f"{n} {expo[n]:.3f}" for n in NAMES))
print("  R decay exponent:   " + " ".join(f"{n} {expoR[n]:.3f}" for n in NAMES))

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 4, figsize=(22, 5))
cols = dict(zip(NAMES, ["k", "C1", "C2", "C3", "C0", "C9", "C4"]))
A = np.array(list(steady))
for n in NAMES:
    ax[0].plot(A, [steady[a][n][1] for a in A], "o-", color=cols[n], label=n)
    ax[1].plot(A, [steady[a][n][0] for a in A], "o-", color=cols[n], label=n)
for a_ in ax[:2]:
    a_.axvline(AC, color="0.5", ls=":")
ax[0].set(xlabel="α", ylabel="R = K / K(site-shuffled)", title="Seeds steady state: order beyond density, by estimator")
ax[1].set(xlabel="α", ylabel="K (normalised; lower = tighter bound)", title="Seeds steady state: absolute estimates")
ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
pred = np.array([r["st_pred"] for r in dyn]); est = np.array([r["st9"] for r in dyn])
ax[2].loglog(pred, est, "o", ms=4, label="space-time model (3×3 previous frame)")
xx = np.geomspace(pred.min(), pred.max(), 10)
ax[2].loglog(xx, xx, "k--", lw=1, label="exact: χ·h₂(α)")
ax[2].set(xlabel="χ·h₂(α)  (bits per cell, exact)", ylabel="estimated bits per cell",
          title=f"Dynamical entropy rate: estimate / exact = {ratio9.mean():.2f}\n(≥ 1 always; excess = cost of learning 2⁹ contexts)")
ax[2].legend(fontsize=8)
pred = np.array([r["st_pred"] for r in dyn]); est = np.array([r["st9"] for r in dyn])
for n in NAMES:
    ax[3].loglog(t, [r["K"][n] for r in dec], "-", color=cols[n], label=f"{n}: t^−{expo[n]:.2f}")
ax[3].loglog(t, [r["rho"] for r in dec], "k:", lw=2, label=f"density: t^−{rho_e:.2f}")
ax[3].set(xlabel="updates per cell", ylabel="K", title="Decay at α = 0.395 ≈ α_c")
ax[3].legend(fontsize=7)
fig.tight_layout()
fig.savefig("fig_compressors.png", dpi=120)
json.dump({"steady": {str(a): {n: list(v[n]) if n in NAMES else v[n] for n in v} for a, v in steady.items()},
           "dyn_ratio_mean": float(ratio9.mean()), "dyn_ratio_range": [float(ratio9.min()), float(ratio9.max())],
           "decay_exponents_K": expo, "decay_exponents_R": expoR, "density_exp": rho_e, "chi_exp": chi_e,
           "eca": R["eca"]}, open("compare_summary.json", "w"), indent=1, default=float)
print("saved fig_compressors.png, compare_summary.json")

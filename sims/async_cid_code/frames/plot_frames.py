"""Figures of the 2x2 crossover and the Day & Night pinning transition from the stored frames.

  fig_frames_2x2.png        rows: whole board at tau = 10^4 with unstable cells marked; 64 x 64 zoom;
                            flip-rate map over the last 200 updates per cell. Columns: alpha across
                            the crossover. Bottom: activity chi(tau) for each alpha.
  fig_frames_daynight.png   rows: alpha (walls pinned at 0.28-0.32, moving at 0.34, 0.40);
                            columns: tau = 10, 100, 1000, 10^4 and the flip-rate map. Bottom: chi(tau).

  fig_frames_highlife.png   HighLife: the same layout across alpha_c ~ 0.961, with two seeds at alpha = 0.96
                            (one survives, one freezes) and a tau = 5000 column; crops follow the activity.
  fig_frames_life.png       Life: rows alpha from the labyrinth (0.10) through the active phase to the frozen
                            phase above alpha_c (0.94); columns tau = 10 ... 10^4, a 48 x 48 zoom and the
                            flip-rate map. Bottom: chi(tau) and d(tau).

Input: frames_2x2.npz, frames_daynight.npz, frames_life.npz, frames_highlife.npz (simulate_frames.py). Run from this directory.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.gridspec import GridSpec

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "regular"})
INK, INK2 = "#191919", "#666666"
ACCENT = "#f47230"  # unstable cells
# 0 = dead, 1 = live, 2 = unstable (any state)
CMAP_2x2 = ListedColormap(["#ffffff", "#4a4a4a", ACCENT])
CMAP_DN = ListedColormap(["#e8e8e8", "#7a7a7a", ACCENT])
ACCENT_LIGHT = "#f9c4a6"
CMAP_LIFE = ListedColormap(["#ffffff", "#4a4a4a", ACCENT_LIGHT, ACCENT])
FLIPS = plt.get_cmap("Blues").copy()
FLIPS.set_bad("#ffffff")


def fa(a):
    """0.2 -> '0.20', 0.235 -> '0.235'"""
    t = f"{a:.3f}".rstrip("0")
    return t + "0" * max(0, 4 - len(t))


def ramp(n):
    return [plt.get_cmap("Blues")(x) for x in np.linspace(0.45, 0.95, n)]


def board(ax, s, act, cmap, crop=None, split_unstable=False):
    img = s.astype(int).copy()
    if split_unstable:   # 2 = unstable dead, 3 = unstable live
        img[act] = 2 + s[act].astype(int)
    else:
        img[act] = 2
    if crop is not None:
        img = img[crop]
    ax.imshow(img, cmap=cmap, vmin=0, vmax=cmap.N - 1, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_color("#bbbbbb"); sp.set_linewidth(0.6)


def flip_map(ax, flips, alpha, window):
    rate = flips / (window / alpha)  # flips per step...
    rate = rate / alpha              # ...per update of the cell
    rate = np.ma.masked_where(rate <= 0, rate)
    im = ax.imshow(rate, cmap=FLIPS, norm=LogNorm(1e-3, 1), interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_color("#bbbbbb"); sp.set_linewidth(0.6)
    return im


def chi_panel(ax, d, alphas, labels, absorbed_note=True, group_frozen=False, gap=0.22, frozen_left=False):
    cols = ramp(len(alphas))
    ends = []
    frozen = []
    for a, c, lab in zip(alphas, cols, labels):
        t, chi, _ = d[f"a{a}_series"]
        m = chi > 0
        ax.loglog(t[m], chi[m], color=c, lw=2)
        if absorbed_note and not m[-1]:
            k = np.where(m)[0][-1]
            ax.plot(t[k], chi[k], marker="x", color=c, ms=8, mew=2)
            frozen.append((t[k], chi[k], fa(a)))
            if group_frozen:
                continue
        if m.any():
            ends.append([np.log10(chi[m][-1]), t[m][-1], chi[m][-1], lab])
    if group_frozen and frozen:
        tx = max(f[0] for f in frozen); cy = min(f[1] for f in frozen)
        tx0 = min(f[0] for f in frozen)
        if frozen_left:
            ax.annotate("α = " + ", ".join(f[2] for f in frozen) + "\nfrozen (×)", (tx0, cy), xytext=(-12, 0),
                        textcoords="offset points", va="center", ha="right", fontsize=8, color=INK)
        else:
            ax.annotate("α = " + ", ".join(f[2] for f in frozen) + "\nfrozen (×)", (tx, cy), xytext=(10, 8),
                        textcoords="offset points", va="bottom", fontsize=8, color=INK)
    # spread end labels at least 0.22 decades apart
    ends.sort()
    if ends:
        orig = np.mean([e[0] for e in ends])
        for k in range(1, len(ends)):
            ends[k][0] = max(ends[k][0], ends[k - 1][0] + gap)
        shift = np.mean([e[0] for e in ends]) - orig   # keep the label block centred on the curves
        lo = min(e[0] for e in ends) - shift
        floor = np.log10(min(e[2] for e in ends))
        shift -= max(0.0, floor - gap - lo) if lo < floor - gap else 0.0
        for e in ends:
            e[0] -= shift
    for ly, tx, cy, lab in ends:
        ax.annotate(lab, (tx, cy), xytext=(tx * 1.15, 10 ** ly), textcoords="data", va="center",
                    fontsize=8, color=INK)
    ax.set_xlabel("τ (updates per cell)", color=INK2)
    ax.set_ylabel("activity χ (unstable fraction)", color=INK2)
    ax.grid(True, which="major", color="#eeeeee", lw=0.6)
    ax.tick_params(colors=INK2)


def legend_strip(fig, x, y, cmap_cols, names):
    for k, (c, n) in enumerate(zip(cmap_cols, names)):
        fig.patches.append(plt.Rectangle((x + k * 0.14, y), 0.012, 0.012, transform=fig.transFigure,
                                         facecolor=c, edgecolor="#999999", lw=0.5))
        fig.text(x + k * 0.14 + 0.017, y + 0.006, n, va="center", fontsize=8.5, color=INK)


# ---------------- 2x2 crossover ----------------
d = np.load("frames_2x2.npz")
alphas = list(d["alphas"])
window = int(d["window_teff"])
fig = plt.figure(figsize=(14, 12.4))
gs = GridSpec(4, len(alphas), figure=fig, height_ratios=[1, 1, 1, 1.05], hspace=0.28, wspace=0.06,
              left=0.10, right=0.92, top=0.865, bottom=0.06)
zoom = (slice(96, 160), slice(96, 160))
for j, a in enumerate(alphas):
    s = d[f"a{a}_frames"][-1]; act = d[f"a{a}_active"][-1]
    chi_end = d[f"a{a}_series"][1][-1]
    ax = fig.add_subplot(gs[0, j]); board(ax, s, act, CMAP_2x2)
    ax.set_title(f"α = {fa(a)}\nχ = {chi_end:.2g}, d = {s.mean():.3f}", color=INK)
    ax.add_patch(plt.Rectangle((95.5, 95.5), 64, 64, fill=False, ec="#257de0", lw=1))
    ax = fig.add_subplot(gs[1, j]); board(ax, s, act, CMAP_2x2, crop=zoom)
    ax = fig.add_subplot(gs[2, j]); im = flip_map(ax, d[f"a{a}_flips"], a, window)
fig.text(0.015, 0.775, "whole board\nτ = 10⁴", fontsize=9, color=INK2, va="center")
fig.text(0.015, 0.575, "64 × 64 zoom\n(blue box)", fontsize=9, color=INK2, va="center")
fig.text(0.015, 0.375, f"flip rate over\nthe last {window}\nupdates per cell", fontsize=9, color=INK2, va="center")
cax = fig.add_axes([0.935, 0.30, 0.01, 0.16])
cb = fig.colorbar(im, cax=cax); cb.set_label("flips per update", color=INK2); cb.outline.set_visible(False)
ax = fig.add_subplot(gs[3, 1:4])
chi_panel(ax, d, alphas, [f"α = {fa(a)}" for a in alphas])
ax.set_title("Activity collapses ~1000-fold between α = 0.20 and 0.30, but no board fully freezes", loc="left", color=INK)
fig.suptitle("2x2 (B36/S125): the sharp crossover at α ≈ 0.245", x=0.10, ha="left", fontsize=13, color=INK, y=0.975)
fig.text(0.10, 0.945, "Below the crossover the board is a dense, uniformly active soup; above it the activity condenses "
         "into a few persistent sites among frozen debris. L = 256, original seeds.", fontsize=9, color=INK2)
legend_strip(fig, 0.10, 0.918, ["#ffffff", "#4a4a4a", ACCENT], ["dead", "live", "unstable (would change)"])
fig.savefig("fig_frames_2x2.png", dpi=150)
plt.close(fig)

# ---------------- Day & Night pinning ----------------
d = np.load("frames_daynight.npz")
alphas = list(d["alphas"])
L_ = d[f"a{alphas[0]}_frames"].shape[-1]
times = list(d["frame_teff"])
window = int(d["window_teff"])
ZW = 48  # zoom window


def wall_window(s):
    """Top-left corner of the ZW x ZW window (on the torus) with the most domain wall."""
    w = (s != np.roll(s, 1, 0)) | (s != np.roll(s, 1, 1))
    c = np.cumsum(np.cumsum(np.pad(w, ((0, ZW), (0, ZW)), mode="wrap"), 0), 1).astype(np.int64)
    c = np.pad(c, ((1, 0), (1, 0)))
    tot = c[ZW:ZW + L_, ZW:ZW + L_] - c[:L_, ZW:ZW + L_] - c[ZW:ZW + L_, :L_] + c[:L_, :L_]
    return np.unravel_index(np.argmax(tot), tot.shape)


fig = plt.figure(figsize=(15.5, 17))
gs = GridSpec(len(alphas) + 1, len(times) + 2, figure=fig, height_ratios=[1] * len(alphas) + [1.15],
              hspace=0.16, wspace=0.05, left=0.12, right=0.93, top=0.905, bottom=0.05)
for i, a in enumerate(alphas):
    t_s, chi_s, _ = d[f"a{a}_series"]
    frozen = chi_s[-1] == 0
    for j, te in enumerate(times):
        ax = fig.add_subplot(gs[i, j])
        board(ax, d[f"a{a}_frames"][j], d[f"a{a}_active"][j], CMAP_DN)
        if i == 0:
            ax.set_title("τ = " + {10: "10", 100: "10²", 1000: "10³", 10000: "10⁴"}[int(te)], color=INK)
    # zoom on the wiggliest stretch of wall at tau = 10^4
    s_end, a_end = d[f"a{a}_frames"][-1], d[f"a{a}_active"][-1]
    r0, c0 = wall_window(s_end)
    ax.add_patch(plt.Rectangle((c0 - 0.5, r0 - 0.5), ZW, ZW, fill=False, ec="#257de0", lw=1.2))
    rows = np.arange(r0, r0 + ZW) % L_; cols_ = np.arange(c0, c0 + ZW) % L_
    axz = fig.add_subplot(gs[i, len(times)])
    board(axz, s_end[np.ix_(rows, cols_)], a_end[np.ix_(rows, cols_)], CMAP_DN)
    if i == 0:
        axz.set_title(f"τ = 10⁴, {ZW} × {ZW} zoom\n(blue box)", color=INK)
    ax = fig.add_subplot(gs[i, len(times) + 1])
    im = flip_map(ax, d[f"a{a}_flips"], a, window)
    if i == 0:
        ax.set_title(f"flip rate over the last\n{window} updates per cell", color=INK)
    if d[f"a{a}_flips"].sum() == 0:
        ax.text(0.5, 0.5, "frozen:\nno flips", ha="center", va="center", transform=ax.transAxes,
                color=INK2, fontsize=9)
    if frozen:
        t_abs = t_s[np.where(chi_s > 0)[0][-1]]
        state = f"walls pinned\nfrozen by τ ≈ {t_abs:.0f}"
    else:
        state = f"walls moving\nχ(10⁴) = {chi_s[-1]:.4f}"
    pos = fig.axes[-1].get_position()
    fig.text(0.015, (pos.y0 + pos.y1) / 2, f"α = {fa(a)}\n{state}", fontsize=9.5, color=INK, va="center")
cax = fig.add_axes([0.94, 0.62, 0.008, 0.12])
cb = fig.colorbar(im, cax=cax); cb.set_label("flips per update", color=INK2); cb.outline.set_visible(False)
ax = fig.add_subplot(gs[len(alphas), 1:5])
chi_panel(ax, d, alphas, [f"α = {fa(a)}" for a in alphas], group_frozen=True, frozen_left=True)
ax.set_title("Wall activity: pinned runs drop to zero (×); above threshold it decays as domains grow", loc="left", color=INK)
fig.suptitle("Day & Night (B3678/S34678): domain walls pin at low α", x=0.12, ha="left", fontsize=13, color=INK, y=0.985)
fig.text(0.12, 0.962, "Slow updating smooths the walls until no cell is unstable (α ≤ 0.32 at L = 256); faster updating "
         "keeps them rough and coarsening. L = 256, original seeds.", fontsize=9, color=INK2)
legend_strip(fig, 0.12, 0.940, ["#e8e8e8", "#7a7a7a", ACCENT], ["state 0", "state 1", "unstable (would change)"])
fig.savefig("fig_frames_daynight.png", dpi=130)
plt.close(fig)

# ---------------- Life-like rules: alpha x time panels ----------------
TLAB = {10: "10", 100: "10²", 1000: "10³", 5000: "5×10³", 10000: "10⁴"}


def busiest_window(stack, w):
    """Top-left corner of the w x w window (not wrapping the edge) with the most unstable cells in the
    LAST frame that still has any: the crop follows where the activity ends up, not the early soup."""
    live = [k for k in range(len(stack)) if stack[k].any()]
    tot = stack[live[-1]].astype(np.int64)
    c = np.pad(np.cumsum(np.cumsum(tot, 0), 1), ((1, 0), (1, 0)))
    win = c[w:, w:] - c[:-w, w:] - c[w:, :-w] + c[:-w, :-w]
    return np.unravel_index(np.argmax(win), win.shape)


def life_like_panel(npz, out, title, subtitle, row_text, crop_mode="centre", crop=96, chi_title="", rho_title=""):
    d = np.load(npz)
    alphas = list(d["alphas"])
    keys = [str(k) for k in d["keys"]] if "keys" in d else [f"a{a}" for a in alphas]
    times = list(d["frame_teff"])
    window = int(d["window_teff"])
    Ln = d[f"{keys[0]}_frames"].shape[-1]
    nt = len(times)
    fig = plt.figure(figsize=(2.55 * (nt + 2) + 1.6, 2.75 * len(keys) + 3.6))
    gs = GridSpec(len(keys) + 1, nt + 2, figure=fig, height_ratios=[1] * len(keys) + [1.2],
                  hspace=0.16, wspace=0.05, left=0.13, right=0.93, top=1 - 1.45 / (2.75 * len(keys) + 3.6),
                  bottom=0.045)
    for i, (a, k) in enumerate(zip(alphas, keys)):
        t_s, chi_s, rho_s = d[f"{k}_series"]
        fr, ac = d[f"{k}_frames"], d[f"{k}_active"]
        if crop_mode == "active" and ac.sum() > 0:
            r0, c0 = busiest_window(ac, crop)
        else:
            r0 = c0 = (Ln - crop) // 2
        rows = np.arange(r0, r0 + crop) % Ln; cols_ = np.arange(c0, c0 + crop) % Ln
        for j, te in enumerate(times):
            ax = fig.add_subplot(gs[i, j])
            board(ax, fr[j][np.ix_(rows, cols_)], ac[j][np.ix_(rows, cols_)], CMAP_LIFE, split_unstable=True)
            if i == 0:
                ax.set_title(f"τ = {TLAB[int(te)]}\n({crop} × {crop} crop)", color=INK)
        axw = fig.add_subplot(gs[i, nt])
        board(axw, fr[-1], ac[-1], CMAP_LIFE, split_unstable=True)
        axw.add_patch(plt.Rectangle((c0 - 0.5, r0 - 0.5), crop, crop, fill=False, ec="#257de0", lw=1.2))
        if i == 0:
            axw.set_title(f"τ = {TLAB[int(times[-1])]}, whole board\n(blue box = crop)", color=INK)
        ax = fig.add_subplot(gs[i, nt + 1])
        im = flip_map(ax, d[f"{k}_flips"], a, window)
        if i == 0:
            ax.set_title(f"flip rate over the last\n{window} updates per cell", color=INK)
        if d[f"{k}_flips"].sum() == 0:
            ax.text(0.5, 0.5, "frozen:\nno flips", ha="center", va="center", transform=ax.transAxes,
                    color=INK2, fontsize=9)
        pos = fig.axes[-1].get_position()
        if chi_s[-1] > 0:
            stats = f"d = {rho_s[-1]:.3f}, χ = {chi_s[-1]:.3f}"
        else:
            t_abs = t_s[np.where(chi_s > 0)[0][-1]]
            stats = f"d = {rho_s[-1]:.3f}, χ = 0\nfroze at τ ≈ {t_abs:.0f}"
        fig.text(0.012, (pos.y0 + pos.y1) / 2, f"α = {fa(a)}\n{row_text[k]}\n{stats}",
                 fontsize=9.5, color=INK, va="center")
    cax = fig.add_axes([0.94, 0.66, 0.008, 0.11])
    cb = fig.colorbar(im, cax=cax); cb.set_label("flips per update", color=INK2); cb.outline.set_visible(False)
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    sub = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[len(keys), :], wspace=0.32)
    ax = fig.add_subplot(sub[0, 0])
    labels = []
    for a, k in zip(alphas, keys):
        sd = int(d[f"{k}_seed"])
        labels.append(f"α = {fa(a)}" + (f" (seed {sd})" if k != f"a{a}" else ""))
    # chi_panel reads d[f"a{alpha}_series"]; pass a view keyed by run instead
    view = {f"a{i}_series": d[f"{k}_series"] for i, k in enumerate(keys)}
    chi_panel(ax, view, list(range(len(keys))), labels, group_frozen=False, gap=0.14)
    ax.set_title(chi_title, loc="left", color=INK)
    ax2 = fig.add_subplot(sub[0, 1])
    cols = ramp(len(keys))
    ends = []
    for k, c, lab in zip(keys, cols, labels):
        t, _, rho = d[f"{k}_series"]
        ax2.semilogx(t, rho, color=c, lw=2)
        ends.append([rho[-1], t[-1], lab])
    ends.sort()
    for q in range(1, len(ends)):
        ends[q][0] = max(ends[q][0], ends[q - 1][0] + 0.022)
    for y, tx, lab in ends:
        ax2.annotate(lab, (tx * 1.15, y), va="center", fontsize=8, color=INK)
    ax2.set_xlabel("τ (updates per cell)", color=INK2); ax2.set_ylabel("density d", color=INK2)
    ax2.grid(True, which="major", color="#eeeeee", lw=0.6); ax2.tick_params(colors=INK2)
    ax2.set_title(rho_title, loc="left", color=INK)
    H = 2.75 * len(keys) + 3.6
    fig.suptitle(title, x=0.13, ha="left", fontsize=13, color=INK, y=1 - 0.22 / H)
    fig.text(0.13, 1 - 0.62 / H, subtitle, fontsize=9, color=INK2)
    legend_strip(fig, 0.13, 1 - 0.98 / H, ["#ffffff", "#4a4a4a", ACCENT_LIGHT, ACCENT],
                 ["dead", "live", "dead, unstable", "live, unstable"])
    fig.savefig(out, dpi=130)
    plt.close(fig)


life_like_panel(
    "frames_life.npz", "fig_frames_life.png",
    "Conway's Life (B3/S23) under α-asynchronous updating: from labyrinth to frozen ash",
    "Slow updating (α ≲ 0.3) builds a maze of one-cell-wide live stripes that keeps flickering; "
    "it gives way to an active soup by α ≈ 0.7 and freezes above α_c ≈ 0.911. L = 256, d₀ = 0.35.",
    {"a0.1": "labyrinth", "a0.3": "labyrinth", "a0.5": "labyrinth patches\nin active soup",
     "a0.7": "active soup", "a0.8": "active patches\namong still lifes", "a0.94": "frozen still lifes\n(α > α_c = 0.911)"},
    crop_mode="centre",
    chi_title="Activity: steady for every α < α_c; the frozen run dies",
    rho_title="Density: the labyrinth packs ~43% live cells")

life_like_panel(
    "frames_highlife.npz", "fig_frames_highlife.png",
    "HighLife (B36/S23) under α-asynchronous updating: the transition at α_c ≈ 0.961",
    "Below α_c activity survives in drifting patches; at α_c survival is a coin flip (two seeds at α = 0.96, one "
    "freezes late); above it the board freezes into still lifes. L = 256, d₀ = 0.35; crops follow the activity.",
    {"a0.3": "dense active soup\n(no labyrinth)", "a0.9": "active patches\namong still lifes", "a0.94": "sparse active\npatches",
     "a0.96s0": "at α_c: survives", "a0.96s1": "at α_c: freezes", "a0.98": "frozen still lifes\n(α > α_c)"},
    crop_mode="active",
    chi_title="Activity: near α_c the runs die late, at τ ~ 3×10³–10⁴",
    rho_title="Density")

print("saved fig_frames_2x2.png, fig_frames_daynight.png, fig_frames_life.png, fig_frames_highlife.png")

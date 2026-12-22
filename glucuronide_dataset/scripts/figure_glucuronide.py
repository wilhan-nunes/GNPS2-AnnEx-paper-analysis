"""Figure for the glucuronide reaction library. Run after evaluate.py: python -I -B figure_glucuronide.py"""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
BLUE, GREY, RED = "#1f5f99", "#b4b2ad", "#b2493f"  # class colors shared with Figures 1 and 3
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 7,
                     "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "axes.titlesize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "svg.fonttype": "none", "figure.facecolor": "white"})
d = pd.read_csv(ROOT / "data/evaluation_per_compound.csv")
MODES = [("pos", "Positive"), ("neg", "Negative")]
n = {m: int((d["mode"] == m).sum()) for m, _ in MODES}


def roc(flag, wrong):
    order = np.argsort(-flag, kind="stable")
    f, w = flag[order], wrong[order]
    last = np.r_[f[1:] != f[:-1], True]
    return np.r_[0, np.cumsum(~w)[last] / (~w).sum()], np.r_[0, np.cumsum(w)[last] / w.sum()]


fig = plt.figure(figsize=(7.0, 4.7))
top = fig.add_gridspec(1, 3, left=0.07, right=0.99, top=0.89, bottom=0.60, wspace=0.32, width_ratios=[1.25, 1, 1])
low = fig.add_gridspec(1, 2, left=0.17, right=0.87, top=0.43, bottom=0.085, wspace=0.55)

a = fig.add_subplot(top[0])
x, ticks = 0, []
for level, level_name in (("formula", "Formula"), ("exact", "Structure")):
    for m, mode_name in MODES:
        t = d[d["mode"] == m]
        for off, col, fill in ((-0.19, "app", "#444444"), (0.19, "top", "white")):
            v = 100 * t[f"{col}_{level}"].mean()
            a.bar(x + off, v, 0.36, color=fill, edgecolor="#444444", linewidth=0.6)
            a.text(x + off, v + 2, f"{v:.0f}", ha="center", va="bottom", fontsize=7)
        ticks.append(f"{level_name}\n{mode_name[:3]}.")
        x += 1
a.set_xticks(range(4), ticks)
a.set_ylim(0, 112)
a.set_ylabel("Correct (%)")
a.legend(handles=[mpl.patches.Patch(color="#444444", label="GNPS2-AnnEx"),
                  mpl.patches.Patch(facecolor="white", edgecolor="#444444", label="Top cosine")],
         frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.2)

CLASSES = [("Consistent evidence", BLUE, "Consistent"), ("Inconclusive", GREY, "Inconclusive"),
           ("Inconsistent evidence", RED, "Inconsistent")]
axes = []
for i, (level, title) in enumerate((("formula", "Correct formula"), ("exact", "Correct planar structure"))):
    ax = fig.add_subplot(top[1 + i])
    axes.append(ax)
    for j, (m, _) in enumerate(MODES):
        for k, (label, color, _) in enumerate(CLASSES):
            t = d[(d["mode"] == m) & (d.label == label)]
            v, pos = 100 * t[f"app_{level}"].mean(), j + 0.27 * (k - 1)
            ax.bar(pos, v, 0.25, color=color)
            ax.text(pos, v + 2, f"{v:.0f}", ha="center", va="bottom", fontsize=7)
            ax.text(pos, 3, f"{len(t)}", ha="center", va="bottom", rotation=90, fontsize=7,
                    color="black" if color == GREY else "white")
    ax.set_xticks([0, 1], [name for _, name in MODES])
    ax.set_ylim(0, 112)
    ax.set_title(title, pad=3)
fig.legend(handles=[mpl.patches.Patch(color=c, label=s) for _, c, s in CLASSES], frameon=False, ncol=3,
           loc="upper center", bbox_to_anchor=(0.71, 0.995), handlelength=1.2)

lower = []
for i, (m, mode_name) in enumerate(MODES):
    ax = fig.add_subplot(low[i])
    lower.append(ax)
    t = d[(d["mode"] == m) & (d.label != "Structure unknown")]
    wrong = ~t.app_exact.to_numpy(bool)
    for col, label, color, style in (("f_app", "GNPS2-AnnEx", "black", "-"), ("f_cosine", "Cosine", BLUE, "--"),
                                     ("f_gap", "Top-two gap", RED, ":")):
        fx, ty = roc(t[col].to_numpy(float), wrong)
        ax.plot(fx, ty, color=color, ls=style, lw=1.2, label=f"{label} ({np.trapz(ty, fx):.2f})")
    ax.plot([0, 1], [0, 1], color="#cccccc", lw=0.6, zorder=0)
    ax.set_aspect("equal")
    ax.set_xlabel("Correct structures flagged")
    ax.set_title(f"{mode_name}: {wrong.sum()} wrong, {(~wrong).sum()} correct", pad=3)
    ax.legend(frameon=False, loc="lower right", title="AUC", title_fontsize=7, bbox_to_anchor=(1.62, 0.0))
    ax.set_ylabel("Wrong structures flagged")

for letter, ax, dx in (("a", a, 0.0), ("b", axes[0], -0.03), ("c", axes[1], -0.03), ("d", lower[0], -0.07),
                       ("e", lower[1], -0.07)):
    box = ax.get_position()
    fig.text(max(0.004, box.x0 - 0.06 if letter in "a" else box.x0 + dx), box.y1 + 0.035, letter, fontsize=11,
             fontweight="bold")
fig.savefig(ROOT / "figures/glucuronide_benchmark.svg")
fig.savefig(ROOT / "figures/glucuronide_benchmark.png", dpi=300)

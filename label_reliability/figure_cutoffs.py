"""Supplementary figure: reliability of the labels and sensitivity to cutoffs and weights. 7 in wide, text >= 7 pt, white background.
Reads results/*.csv written by analyze.py."""
import ast
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import logging
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

HERE = Path(__file__).resolve().parent
R = HERE / "results"
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "svg.fonttype": "none", "figure.facecolor": "white", "axes.facecolor": "white"})
BLUE, GREY, RED, INK, MID, LIGHT = "#1f5f99", "#b4b2ad", "#b2493f", "#2b2b2b", "#6b6b6b", "#9a9a9a"
LABELS = [("Consistent evidence", BLUE, "Consistent"), ("Inconclusive", GREY, "Inconclusive"), ("Inconsistent evidence", RED, "Inconsistent")]

lab = pd.read_csv(R / "label_reliability.csv")
bins = pd.read_csv(R / "reliability_by_score_bin.csv")
curve = pd.read_csv(R / "flagging_curve.csv")
cut = pd.read_csv(R / "cutoff_shift_label_changes.csv")
wt = pd.read_csv(R / "weight_scenarios.csv")

fig = plt.figure(figsize=(7, 8.3))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.15], hspace=0.6, wspace=0.42, left=0.11, right=0.97, top=0.955, bottom=0.07)
def panel(ax, letter): ax.text(-0.02, 1.14, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")
def clean(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)

# a: correct share per label
ax = fig.add_subplot(gs[0, 0]); panel(ax, "a"); clean(ax)
sets = [("glucuronide pos (n=468)", "Positive mode"), ("glucuronide neg (n=267)", "Negative mode")]
w = 0.26
for gi, (name, title) in enumerate(sets):
    for li, (lname, col, short) in enumerate(LABELS):
        r = lab[(lab.set == name) & (lab.label == lname)].iloc[0]
        ci = ast.literal_eval(r.planar_ci); x = gi + (li - 1) * (w + 0.03)
        ax.bar(x, r.planar_pct, width=w, color=col, lw=0)
        ax.errorbar(x, r.planar_pct, yerr=[[r.planar_pct - ci[0]], [ci[1] - r.planar_pct]], color=INK, lw=0.7, capsize=1.5)
        ax.text(x, 3, f"{int(r.n)}", ha="center", va="bottom", fontsize=7, color="white" if col != GREY else INK)
ax.set_xticks([0, 1]); ax.set_xticklabels([t for _, t in sets]); ax.set_ylim(0, 105); ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("Correct planar structure (%)")
ax.set_title("Share correct per label (number of compounds at the base of each bar)", loc="left", fontsize=7, pad=4)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, lw=0) for _, c, _ in LABELS], labels=[s for _, _, s in LABELS], ncol=3, frameon=False,
          loc="upper center", bbox_to_anchor=(0.5, -0.12), handlelength=1.0, columnspacing=1.0)

# b: correct share by score bin
ax = fig.add_subplot(gs[0, 1]); panel(ax, "b"); clean(ax)
order = ["<40", "40-55", "55-70", "70-80", "80-90", ">=90"]; names = ["<40", "40–55", "55–70", "70–80", "80–90", "≥90"]
for set_name, style, mk, lbl in (("glucuronide pos", "-", "o", "Positive"), ("glucuronide neg", "--", "s", "Negative")):
    d = bins[bins.set == set_name].set_index("score_bin").reindex(order)
    ax.plot(range(6), d.planar_pct, style, color=INK, marker=mk, ms=3.5, lw=0.9, label=lbl)
    for i, (v, n) in enumerate(zip(d.planar_pct, d.n)):
        if not np.isnan(v) and n < 15: ax.text(i, v - 7, f"n={int(n)}", ha="center", fontsize=7, color=MID)
for x, t in ((1.5, "55"), (3.5, "80")): ax.axvline(x, color=LIGHT, lw=0.7, ls=":"); ax.text(x, 101, t, ha="center", va="bottom", fontsize=7, color=MID)
ax.set_xticks(range(6)); ax.set_xticklabels(names); ax.set_ylim(0, 105); ax.set_xlabel("Score"); ax.set_ylabel("Correct planar structure (%)")
ax.legend(frameon=False, loc="lower right", handlelength=2.2)

# c, d: flagging curves
def curve_panel(ax, letter, mode, title):
    panel(ax, letter); clean(ax)
    g = curve[curve.set == f"glucuronide {mode}"]; r = curve[curve.set == f"removed compound {mode}"]
    ax.plot(g.t, g.wrong_flagged_pct, "-", color=INK, lw=1.0, label="Wrong")
    ax.plot(g.t, g.correct_flagged_pct, "--", color=MID, lw=1.0, label="Correct")
    ax.plot(r.t, r.wrong_flagged_pct, ":", color=INK, lw=1.2, label="Wrong, correct compound removed")
    for x in (55, 80): ax.axvline(x, color=LIGHT, lw=0.7, ls=":"); ax.text(x, 101, str(x), ha="center", va="bottom", fontsize=7, color=MID)
    ax.set_xlim(30, 95); ax.set_ylim(0, 100); ax.set_xlabel("Flag annotations with a score below"); ax.set_ylabel("Annotations flagged (%)")
    ax.set_title(title, loc="left", fontsize=7, pad=14)
    return ax
curve_panel(fig.add_subplot(gs[1, 0]), "c", "pos", "Positive mode")
curve_panel(fig.add_subplot(gs[1, 1]), "d", "neg", "Negative mode")
fig.legend(handles=[Line2D([0], [0], color=INK, ls="-", lw=1.0), Line2D([0], [0], color=MID, ls="--", lw=1.0), Line2D([0], [0], color=INK, ls=":", lw=1.2)],
           labels=["Wrong annotations", "Correct annotations", "Wrong annotations, correct compound removed"], loc="center", ncol=3, frameon=False,
           bbox_to_anchor=(0.54, 0.372), handlelength=2.2, columnspacing=1.6)

# e: sensitivity (share of labels changed)
ax = fig.add_subplot(gs[2, :]); clean(ax)
pos = ax.get_position(); ax.set_position([0.25, pos.y0, 0.97 - 0.25, pos.height]); fig.text(0.04, pos.y1 + 0.03, "e", fontsize=9, fontweight="bold", ha="left", va="bottom")
ax.set_title("Share of labels that change (weights: range over the 12 single-weight changes, marker at the maximum)", loc="left", fontsize=7, pad=4)
rows = [("Cutoff 80 → 75", "75/55"), ("Cutoff 80 → 85", "85/55"), ("Cutoff 55 → 50", "80/50"), ("Cutoff 55 → 60", "80/60"),
        ("Both cutoffs −5", "75/50"), ("Both cutoffs +5", "85/60"), ("One weight ±20%", "w_single"), ("Equal weights", "w_equal")]
sets = [("glucuronide pos", "Glucuronide, positive", "o"), ("glucuronide neg", "Glucuronide, negative", "s"), ("PlusRise", "PlusRise urine", "^")]
for yi, (lab_, key) in enumerate(rows):
    y = -yi
    for si, (sname, _, mk) in enumerate(sets):
        yy = y + (1 - si) * 0.2
        if key.startswith("w_"):
            d = wt[(wt.set == sname) & (wt.scenario != "default")]
            if key == "w_single":
                v = d[~d.scenario.str.startswith("equal")].labels_changed_pct
                ax.hlines(yy, v.min(), v.max(), color=INK, lw=1.2); ax.plot([v.max()], [yy], mk, color=INK, ms=3.5)
            else:
                ax.plot([d[d.scenario == "equal weights"].labels_changed_pct.iloc[0]], [yy], mk, color=INK, ms=3.5)
        else:
            ax.plot([cut[cut.set == sname][key].iloc[0]], [yy], mk, color=INK, ms=3.5)
ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlim(0, 40); ax.set_ylim(-len(rows) + 0.4, 0.6)
ax.axhline(-5.5, color=LIGHT, lw=0.6); ax.set_xlabel("Labels that change (%)")
ax.legend(handles=[Line2D([0], [0], marker=mk, color=INK, lw=0, ms=3.5, label=n) for _, n, mk in sets], frameon=False, loc="upper right", handletextpad=0.3)
for ext in ("svg", "png"): fig.savefig(HERE / f"figures/label_reliability_SI_figure.{ext}", dpi=300 if ext == "png" else None, facecolor="white")
print("saved")

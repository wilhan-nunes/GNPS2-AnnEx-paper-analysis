"""MSMLS benchmark figure, and a combined MSMLS + glucuronide figure, in the style of
glucuronide_dataset/scripts/figure_glucuronide.py. Run from this folder: python figure3.py"""
import csv, json, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

src = open("evaluate.py").read()
exec(src.split("# ---------- truth units")[0])
BLUE, GREY, RED = "#1f5f99", "#b4b2ad", "#b2493f"
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 7,
                     "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "axes.titlesize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "svg.fonttype": "none", "figure.facecolor": "white"})
CLASSES = [("Consistent evidence", BLUE, "Consistent"), ("Inconclusive", GREY, "Inconclusive"),
           ("Inconsistent evidence", RED, "Inconsistent")]
CURVES = (("f_app", "GNPS2-AnnEx", "black", "-"), ("f_cosine", "Cosine", BLUE, "--"), ("f_gap", "Cosine gap", RED, ":"))


def msmls(mode):
    x = pd.read_csv("per_standard_results.csv")
    s = x[(x["mode"] == mode) & (x.libs == "all") & (x.group == "main") & (x.status == "scored") & x.in_hits].copy()
    hits = {}
    for r in csv.DictReader(open(f"inputs/{mode}_merged_feature_library_search_results.tsv"), delimiter="\t"):
        hits.setdefault(int(r["query_scan"]), []).append((planar(r["SMILES"], r["INCHI"], r["INCHIAUX"]), float(r["cosine"])))
    app = {str(r["scan"]): r["app_hit"] for r in json.load(open(f"scores_{mode}_all.json"))}
    sel, gap = [], []
    for f in s.feature.astype(float).astype(int):
        a = app[str(f)]; k = planar(a["smiles"], a["inchi"], a["inchikey"])
        own = max(c for h, c in hits[f] if h == k)
        sel.append(own); gap.append(own - max([c for h, c in hits[f] if h != k], default=0))
    return pd.DataFrame(dict(label=s.label, app=s.app_ok.astype(str) == "True", top=s.cos_ok.astype(str) == "True",
                             f_app=-s.score, f_cosine=-np.array(sel), f_gap=-np.array(gap)))


def glucuronide(mode):
    d = pd.read_csv("../../../glucuronide_dataset/data/evaluation_per_compound.csv")
    d = d[d["mode"] == mode]
    return d.assign(app=d.app_exact.astype(bool), top=d.top_exact.astype(bool))


def roc(flag, wrong):
    order = np.argsort(-flag, kind="stable")
    f, w = flag[order], wrong[order]
    last = np.r_[f[1:] != f[:-1], True]
    return np.r_[0, np.cumsum(~w)[last] / (~w).sum()], np.r_[0, np.cumsum(w)[last] / w.sum()]


def overall(ax, sets):
    for x, (_, d) in enumerate(sets):
        for off, col, fill in ((-0.19, "app", "#444444"), (0.19, "top", "white")):
            v = 100 * d[col].mean()
            ax.bar(x + off, v, 0.36, color=fill, edgecolor="#444444", linewidth=0.6)
            ax.text(x + off, v + 2, f"{v:.0f}", ha="center", va="bottom")
    ax.set_xticks(range(len(sets)), [n for n, _ in sets])
    ax.set_ylim(0, 112); ax.set_ylabel("Correct (%)"); ax.set_title("Correct planar structure", pad=3)
    ax.legend(handles=[Patch(color="#444444", label="GNPS2-AnnEx"),
                       Patch(facecolor="white", edgecolor="#444444", label="Top cosine")],
              frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.09), handlelength=1.2)


def by_class(ax, sets):
    for j, (_, d) in enumerate(sets):
        for k, (label, color, _) in enumerate(CLASSES):
            t = d[d.label == label]
            v, pos = 100 * t.app.mean(), j + 0.27 * (k - 1)
            ax.bar(pos, v, 0.25, color=color)
            ax.text(pos, v + 2, f"{v:.0f}", ha="center", va="bottom")
            ax.text(pos, 3, f"{len(t)}", ha="center", va="bottom", rotation=90, color="black" if color == GREY else "white")
    ax.set_xticks(range(len(sets)), [n for n, _ in sets])
    ax.set_ylim(0, 112); ax.set_ylabel("Correct (%)"); ax.set_title("Correct planar structure by label", pad=3)
    ax.legend(handles=[Patch(color=c, label=s) for _, c, s in CLASSES], frameon=False, ncol=3,
              loc="lower center", bbox_to_anchor=(0.5, 1.09), handlelength=1.2)


def curves(ax, name, d):
    d = d[d.label != "Structure unknown"]
    wrong = ~d.app.to_numpy(bool)
    for col, label, color, style in CURVES:
        fx, ty = roc(d[col].to_numpy(float), wrong)
        ax.plot(fx, ty, color=color, ls=style, lw=1.2, label=f"{label} ({np.trapz(ty, fx):.2f})")
        print(name.replace("\n", " "), label, round(float(np.trapz(ty, fx)), 3))
    ax.plot([0, 1], [0, 1], color="#cccccc", lw=0.6, zorder=0)
    ax.set_aspect("equal"); ax.set_xlabel("Correct structures flagged")
    ax.set_title(f"{name}\n{wrong.sum()} wrong, {(~wrong).sum()} correct", pad=3)


def letters(fig, axes, dx=0.055):
    for letter, ax in zip("abcdefgh", axes):
        box = ax.get_position()
        fig.text(max(0.004, box.x0 - dx), box.y1 + 0.03, letter, fontsize=11, fontweight="bold")


pos, neg, gpos, gneg = msmls("pos"), msmls("neg"), glucuronide("pos"), glucuronide("neg")

# MSMLS alone
fig = plt.figure(figsize=(7.0, 4.7))
top = fig.add_gridspec(1, 2, left=0.08, right=0.99, top=0.88, bottom=0.62, wspace=0.25, width_ratios=[1, 1.35])
low = fig.add_gridspec(1, 2, left=0.07, right=0.82, top=0.45, bottom=0.085, wspace=0.75)
sets = [("Positive", pos), ("Negative", neg)]
ax = [fig.add_subplot(top[0]), fig.add_subplot(top[1]), fig.add_subplot(low[0]), fig.add_subplot(low[1])]
overall(ax[0], sets); by_class(ax[1], sets)
for a, (name, d) in zip(ax[2:], sets):
    curves(a, name, d); a.set_ylabel("Wrong structures flagged")
    a.legend(frameon=False, loc="lower right", title="AUC", title_fontsize=7, bbox_to_anchor=(1.62, 0.0))
letters(fig, ax)
fig.savefig("R1_Figure_msmls.svg"); fig.savefig("R1_Figure_msmls.png", dpi=600); plt.close(fig)

# combined: both reference sets
fig = plt.figure(figsize=(7.0, 4.7))
top = fig.add_gridspec(1, 2, left=0.07, right=0.99, top=0.88, bottom=0.57, wspace=0.22, width_ratios=[1, 1.45])
low = fig.add_gridspec(1, 4, left=0.07, right=0.99, top=0.40, bottom=0.085, wspace=0.28)
sets = [("MSMLS\nPos.", pos), ("MSMLS\nNeg.", neg), ("GlcA\nPos.", gpos), ("GlcA\nNeg.", gneg)]
ax = [fig.add_subplot(top[0]), fig.add_subplot(top[1])] + [fig.add_subplot(low[i]) for i in range(4)]
overall(ax[0], sets); by_class(ax[1], sets)
for i, (a, (name, d)) in enumerate(zip(ax[2:], sets)):
    curves(a, name.replace("\n", " "), d)
    a.legend(frameon=False, loc="lower right", handlelength=1.3, fontsize=6, bbox_to_anchor=(1.04, -0.02))
    if i == 0: a.set_ylabel("Wrong structures flagged")
    a.set_xlabel("Correct flagged")
letters(fig, ax, 0.045)
fig.savefig("R1_Figure_2_combined.svg"); fig.savefig("R1_Figure_2_combined.png", dpi=600)

"""Revision Figure 3 (merges submitted Figures 5, 6 and 7): PlusRise urine dataset.

Input   data/plusrise_app_scores.csv : per-scan results exported from the current
        GNPS2-AnnEx HTML app for task b22ff1bc41624e29a28cf6e12fe17ad5 (FBMN)
        --mgf : the task's spectra_reformatted.mgf (precursor charge only)
Output  outputs/figures/revision_figure3.{svg,png}
        outputs/reports/revision_figure3_stats.txt

Requires numpy, pandas, scipy, matplotlib, scikit-posthocs.
"""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scikit_posthocs as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
PROTON = 1.007276
TIERS = ["Consistent evidence", "Inconclusive", "Inconsistent evidence"]
SHORT = ["Consistent", "Inconclusive", "Inconsistent"]
# Diverging blue - neutral - brick; "Structure unknown" is white with hatching.
FILL = ["#1f5f99", "#b4b2ad", "#b2493f"]
BLUE = FILL[0]
COMPONENTS = {
    "support_fraction": "Structure agreement",
    "tanimoto_score": "Tanimoto",
    "cosine_consistency": "Cosine consistency",
    "max_cosine": "Max cosine",
    "shared_peaks_score": "Shared peaks",
    "library_diversity_score": "Library diversity",
    "confidence_score": "Score",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "hatch.linewidth": 0.5,
})


def charges(mgf):
    out, scan, z = {}, None, 1.0
    for line in open(mgf):
        if line.startswith("BEGIN IONS"):
            scan, z = None, 1.0
        elif line.startswith("SCANS="):
            scan = int(line[6:])
        elif line.startswith("CHARGE="):
            z = float(line[7:].strip().rstrip("+-") or 1)
        elif line.startswith("END IONS"):
            out[scan] = z if 1 <= z <= 6 else 1.0
    return out


def letter(ax, s, dx=-30, dy=6):
    ax.annotate(f"({s})", (0, 1), xycoords="axes fraction", xytext=(dx, dy),
                textcoords="offset points", fontsize=9, fontweight="bold")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mgf", required=True)
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "plusrise_app_scores.csv")
    z = df["scan"].map(charges(args.mgf))
    assert z.notna().all(), "scan missing from the MGF"
    df["mw"] = df["precursor_mz"] * z - z * PROTON
    mass = df[df["mw"].between(50, 2000)]
    tiered = mass[mass["confidence_label"].isin(TIERS)]
    out = [f"scans: {len(df)}", df["confidence_label"].value_counts().to_string(),
           f"scans within 50-2000 Da: {len(mass)}"]

    fig = plt.figure(figsize=(7.0, 8.2))
    top, mid, bot = fig.add_gridspec(3, 1, height_ratios=[1, 1.15, 0.9], hspace=0.5)
    row1 = top.subgridspec(1, 3, wspace=0.5, width_ratios=[1.15, 0.9, 1])
    row2 = mid.subgridspec(1, 2, wspace=0.75, width_ratios=[1.15, 1])
    row3 = bot.subgridspec(1, 2, wspace=0.35)
    a, b, c = (fig.add_subplot(row1[i]) for i in range(3))
    d, e = fig.add_subplot(row2[0]), fig.add_subplot(row2[1])
    f, g = fig.add_subplot(row3[0]), fig.add_subplot(row3[1])

    # (a) label share across equal-count entropy bins
    bins = pd.qcut(mass["query_entropy"], 6)
    ct = pd.crosstab(bins, mass["confidence_label"]).reindex(
        columns=TIERS + ["Structure unknown"], fill_value=0)
    pct = ct.div(ct.sum(axis=1), axis=0) * 100
    base = np.zeros(len(pct))
    for col, name, color in zip(ct.columns, SHORT + ["Structure unknown"], FILL + ["white"]):
        a.bar(range(len(pct)), pct[col], bottom=base, width=0.78, color=color, label=name,
              edgecolor="#555555" if color == "white" else "white", linewidth=0.5,
              hatch="////" if color == "white" else None)
        base += pct[col].to_numpy()
    a.set_xticks(range(len(pct)))
    mids = mass.groupby(bins, observed=True)["query_entropy"].median()
    a.set_xticklabels([f"{v:.1f}" for v in mids])
    a.set_ylim(0, 100)
    a.set_xlabel("Spectral entropy (bin median)")
    a.set_ylabel("Features (%)")
    a.legend(frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(-0.05, 1.0),
             handlelength=1, handleheight=0.9, columnspacing=0.8)
    out += ["", "== (a) % per entropy bin ==", pct.round(1).to_string(),
            "n per bin: " + str(ct.sum(axis=1).tolist())]

    # (b) neutral mass by evidence class
    groups = [tiered.loc[tiered["confidence_label"] == t, "mw"].to_numpy() for t in TIERS]
    parts = b.violinplot(groups, showextrema=False, widths=0.85)
    for body, color in zip(parts["bodies"], FILL):
        body.set(facecolor=color, edgecolor="none", alpha=0.55)
    b.boxplot(groups, widths=0.16, showfliers=False, patch_artist=True,
              boxprops=dict(facecolor="white", linewidth=0.7),
              medianprops=dict(color="black", linewidth=1.2),
              whiskerprops=dict(linewidth=0.7), capprops=dict(linewidth=0.7))
    b.set_xticks([1, 2, 3])
    b.set_xticklabels([f"{s} ({len(v)})" for s, v in zip(SHORT, groups)], fontsize=6,
                      rotation=30, ha="right", rotation_mode="anchor")
    b.set_ylabel("Neutral mass (Da)")
    H, p = stats.kruskal(*groups)
    n = sum(map(len, groups))
    eps2 = (H - 3 + 1) / (n - 3)
    mant, expo = f"{p:.1e}".split("e")
    b.set_title(rf"Kruskal–Wallis p = {mant} × $10^{{{int(expo)}}}$", fontsize=6.5, pad=4)
    dunn = sp.posthoc_dunn(tiered, val_col="mw", group_col="confidence_label", p_adjust="holm")
    out += ["", "== (b) neutral mass by class ==", f"n={n} H={H:.3f} p={p:.3e} eps2={eps2:.4f}",
            "medians: " + str({t: round(float(np.median(v)), 1) for t, v in zip(TIERS, groups)}),
            "Dunn (Holm):", dunn.to_string()]

    # (c) entropy against neutral mass
    c.scatter(mass["mw"], mass["query_entropy"], s=3, color="#333333", alpha=0.3, linewidth=0)
    fit = stats.linregress(mass["mw"], mass["query_entropy"])
    xs = np.array([mass["mw"].min(), mass["mw"].max()])
    c.plot(xs, fit.intercept + fit.slope * xs, color=FILL[2], linewidth=1.2)
    r, pr = stats.pearsonr(mass["mw"], mass["query_entropy"])
    rs, ps = stats.spearmanr(mass["mw"], mass["query_entropy"])
    c.set_title(f"r = {r:.2f}, ρ = {rs:.2f}", fontsize=6.5, pad=4)
    c.set_xlabel("Neutral mass (Da)")
    c.set_ylabel("Spectral entropy")
    out += ["", "== (c) mass vs entropy ==", f"Pearson r={r:.3f} p={pr:.2e}; Spearman rho={rs:.3f} p={ps:.2e}"]

    # (d) Tanimoto term against score
    unknown = df["confidence_label"] == "Structure unknown"
    size = lambda h: 3 + 3.2 * h
    d.scatter(df.loc[~unknown, "tanimoto_score"], df.loc[~unknown, "confidence_score"],
              s=size(df.loc[~unknown, "total_matches"]), color=BLUE, alpha=0.28, linewidth=0)
    d.scatter(df.loc[unknown, "tanimoto_score"], df.loc[unknown, "confidence_score"],
              s=size(df.loc[unknown, "total_matches"]), facecolor="none",
              edgecolor="black", linewidth=0.5)
    fit = stats.linregress(df["tanimoto_score"], df["confidence_score"])
    xs = np.array([df["tanimoto_score"].min(), df["tanimoto_score"].max()])
    d.plot(xs, fit.intercept + fit.slope * xs, color="black", linewidth=1)
    d.set_ylim(0, 100)
    d.text(0.02, 0.97, f"r = {fit.rvalue:.2f}", transform=d.transAxes, va="top", fontsize=6.5)
    d.set_xlabel("Tanimoto component")
    d.set_ylabel("Consistency score")
    handles = [d.scatter([], [], s=size(h), color=BLUE, alpha=0.5, linewidth=0, label=str(h))
               for h in (1, 5, 10)]
    handles.append(d.scatter([], [], s=size(4), facecolor="none", edgecolor="black",
                             linewidth=0.5, label="no structure"))
    d.legend(handles=handles, title="Library hits", title_fontsize=6.5, frameon=False,
             ncol=4, loc="lower left", bbox_to_anchor=(0, 1.0), handletextpad=0.2,
             columnspacing=0.9)
    out += ["", "== (d) Tanimoto vs score ==", f"Pearson r={fit.rvalue:.3f} p={fit.pvalue:.2e}"]

    # (e) Spearman correlations
    corr = df[list(COMPONENTS)].corr(method="spearman")
    names = list(COMPONENTS.values())
    shown = np.ma.masked_where(np.triu(np.ones(corr.shape, bool), 1), corr.to_numpy())
    im = e.imshow(shown, cmap="Blues", vmin=0, vmax=1)
    e.set_xticks(range(len(names)), names, rotation=45, ha="right", rotation_mode="anchor")
    e.set_yticks(range(len(names)), names)
    e.tick_params(length=0)
    e.spines[["left", "bottom"]].set_visible(False)
    for i in range(len(names)):
        for j in range(i + 1):
            v = corr.iat[i, j]
            e.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.6,
                   color="white" if v > 0.6 else "black")
    cb = fig.colorbar(im, ax=e, fraction=0.045, pad=0.02)
    cb.set_label("Spearman ρ")
    cb.outline.set_linewidth(0.5)
    out += ["", "== (e) Spearman matrix ==", corr.round(3).to_string()]

    # (f, g) structure agreement and library diversity, as in the submitted figure.
    # (Tanimoto, which ranks close to library diversity, is already shown in (d).)
    pair = ("support_fraction", "library_diversity_score")
    rng = np.random.default_rng(0)
    for ax, col in zip((f, g), pair):
        jitter = rng.uniform(-0.008, 0.008, len(df))
        ax.scatter(df[col] + jitter, df["confidence_score"], s=4, color=BLUE, alpha=0.25, linewidth=0)
        fit = stats.linregress(df[col], df["confidence_score"])
        xs = np.array([df[col].min(), df[col].max()])
        ax.plot(xs, fit.intercept + fit.slope * xs, color="black", linewidth=1)
        ax.set_ylim(0, 100)
        ax.set_xlabel(COMPONENTS[col])
        ax.set_ylabel("Consistency score")
        ax.set_title(f"ρ = {corr.at[col, 'confidence_score']:.2f}", fontsize=6.5, pad=4)
    out += ["", "panels (f), (g): " + ", ".join(COMPONENTS[k] for k in pair)]

    for ax, s in zip((a, b, c), "abc"):
        letter(ax, s, dy=24 if s == "a" else 10)
    letter(d, "d", dy=20)
    letter(e, "e", dx=-70, dy=6)
    letter(f, "f", dy=8)
    letter(g, "g", dy=8)

    figdir, repdir = ROOT / "outputs" / "figures", ROOT / "outputs" / "reports"
    fig.savefig(figdir / "revision_figure3.svg", bbox_inches="tight")
    fig.savefig(figdir / "revision_figure3.png", dpi=600, bbox_inches="tight")
    (repdir / "revision_figure3_stats.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()

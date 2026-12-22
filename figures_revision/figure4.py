"""Revision Figure 4: ReDU biological context for (a) hippurate and (b) histamine.

Run from the analysis folder with the main repository's environment:
    python figures_revision/figure4.py [--refetch]
--refetch queries masst-records.gnps2.org through the main repository's
components.py and rewrites sources/figure4_detection_rates.csv; without it the
saved table is plotted. The current table was recovered from the saved vector
files of submitted Figure 8 (sources/extract_figure8_values.py) because the
query service timed out on 2026-11-30. Writes revision_figure4.{svg,png}.
"""
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV = HERE / "sources" / "figure4_detection_rates.csv"
COMPOUNDS = [("Hippurate", "QIAFMBKCNZACKA"), ("Histamine", "NTYJJOPFIAHURM")]
NON_ANIMAL = {"plant", "environmental", "food", "beverage", "food/beverage", "culture medium",
              "culture", "blank_extraction", "blank", "standard", "qc", "reference material"}
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none",
})


def fetch():
    sys.path.insert(0, str(HERE.parents[1]))
    sys.dont_write_bytecode = True
    import urllib.request
    import components as c
    # these aggregate queries can exceed the app's 30 s timeout
    original = urllib.request.urlopen
    urllib.request.urlopen = lambda req, timeout=None: original(req, timeout=180)
    background, err = c._fetch_redu_background()
    if err or background.empty:
        raise SystemExit(f"ReDU background fetch failed: {err}")
    rows = []
    for name, key in COMPOUNDS:
        hits, _, err = c._fetch_masst_context([key])
        if err or hits.empty:
            raise SystemExit(f"MASST fetch failed for {name}: {err}")
        for level, col in (("organism", "SampleType"), ("tissue", "UBERONBodyPartName")):
            bg, h = background, hits
            if level == "tissue":
                bg, h = (d[d[col].notna() & (d[col] != "")
                           & ~d["SampleType"].str.lower().isin(NON_ANIMAL)] for d in (bg, h))
            total = bg.groupby(col)["num_samples"].sum()
            total = total[total >= 20]  # skip categories ReDU barely samples
            found = h.groupby(col)["num_samples"].sum().reindex(total.index, fill_value=0)
            for cat in total.index:
                rows.append((name, level, cat, int(found[cat]), int(total[cat])))
    df = pd.DataFrame(rows, columns=["compound", "level", "category", "detected", "samples"])
    df["fetched"] = pd.Timestamp.today().strftime("%Y-%m-%d")
    df.to_csv(CSV, index=False)


def main():
    if "--refetch" in sys.argv or not CSV.exists():
        fetch()
    df = pd.read_csv(CSV)
    if "rate" not in df:
        df["rate"] = 100 * df["detected"] / df["samples"]
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.4))
    for row, (name, _) in enumerate(COMPOUNDS):
        for col, level in enumerate(("organism", "tissue")):
            ax = axes[row, col]
            d = df[(df["compound"] == name) & (df["level"] == level)].nlargest(15, "rate")[::-1]
            colors = ["#1f5f99" if c == "urine" else "#9a9a9a" for c in d["category"]]
            ax.barh(d["category"].str.replace("_", " "), d["rate"], color=colors, height=0.75)
            ax.tick_params(axis="y", length=0)
            ax.set_title(f"{name}: " + ("sample type" if level == "organism" else "animal tissue or fluid"),
                         fontsize=7.5)
            if row == 1:
                ax.set_xlabel("ReDU samples with a detection (%)")
    fig.tight_layout(w_pad=2.0, h_pad=1.5)
    for row, s in enumerate("ab"):
        y = axes[row, 0].get_position().y1 + 0.012
        fig.text(0.005, y, f"({s})", fontsize=9, fontweight="bold")
    fig.savefig(HERE / "revision_figure4.svg", bbox_inches="tight")
    fig.savefig(HERE / "revision_figure4.png", dpi=600, bbox_inches="tight")

if __name__ == "__main__":
    main()

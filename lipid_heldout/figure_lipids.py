"""Supplementary figure: lipid tests (held-out library spectra and authentic standards). 7 in wide, text >= 7 pt, white background."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import logging
import matplotlib.pyplot as plt
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "perturbation_pilot"))
from common import LIBS, read_mgf
src = (HERE / "evaluate.py").read_text()
ev = {"__file__": str(HERE / "evaluate.py"), "__name__": "evaluate"}
exec(compile(src[:src.rindex("\nmain()")], "evaluate.py", "exec"), ev)

plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "svg.fonttype": "none", "hatch.linewidth": 0.5, "figure.facecolor": "white", "axes.facecolor": "white"})
BLUE, GREY, RED, INK, MID = "#1f5f99", "#b4b2ad", "#b2493f", "#2b2b2b", "#6b6b6b"
LAB = [("Consistent evidence", BLUE), ("Inconclusive", GREY), ("Inconsistent evidence", RED)]
SHORT = {"fatty acid": "Fatty acids", "glycerophospholipid": "Glycerophospholipids", "glyceride": "Glycerides", "sphingolipid": "Sphingolipids", "acylcarnitine": "Acylcarnitines"}
ORDER = ["fatty acid", "glycerophospholipid", "glyceride", "sphingolipid", "acylcarnitine"]

q, raw, conds, own = ev["prepare"]()
d = pd.read_csv(HERE / "evaluation_per_query.csv")
d["hit"] = d.hit.fillna(False).astype(bool)

fig = plt.figure(figsize=(7, 8.6))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05], hspace=0.62, wspace=0.6, left=0.2, right=0.97, top=0.935, bottom=0.075)
def panel(ax, letter): ax.text(-0.02, 1.16, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")
def clean(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)

# a: hits by library, with and without structure
ax = fig.add_subplot(gs[0, 0]); panel(ax, "a"); clean(ax)
rows = []
for cond in ("present", "absent"):
    g = conds[cond]; t = g.groupby("library_filename").agg(n=("key", "size"), s=("key", lambda x: (x != "").sum()))
    for lib, r in t.iterrows(): rows.append((cond, lib.replace(".mgf", ""), r.n, r.s))
t = pd.DataFrame(rows, columns=["cond", "lib", "n", "s"])
tot = t[t.cond == "present"].set_index("lib").n.sort_values(ascending=False)
top = list(tot.index[:5]); label = {"PNNL-LIPIDS-POSITIVE": "PNNL lipids", "GNPS-NIST14-MATCHES": "NIST14 matches", "MSNLIB-POSITIVE": "MSnLib", "GNPS-N-ACYL-LIPIDS-MASSQL": "N-acyl lipids", "GNPS-LIBRARY": "GNPS-LIBRARY"}
ypos, ylab = [], []
for i, lib in enumerate(top + ["other"]):
    for j, cond in enumerate(("present", "absent")):
        s = t[(t.cond == cond) & ((t.lib == lib) if lib != "other" else (~t.lib.isin(top)))]
        n, st = s.n.sum(), s.s.sum(); y = -(i * 2.6 + j)
        ax.barh(y, st, color=MID, edgecolor=MID, height=0.85, lw=0.4)
        ax.barh(y, n - st, left=st, color="white", edgecolor=MID, hatch="//////", height=0.85, lw=0.4)
        ax.text(n + 12, y, f"{int(n)}", va="center", fontsize=7, color=INK)
    ypos.append(-(i * 2.6 + 0.5)); ylab.append(label.get(lib, lib.replace("-", " ").title()[:18]) if lib != "other" else "Other libraries")
ax.set_yticks(ypos); ax.set_yticklabels(ylab); ax.set_xlim(0, 760); ax.set_xlabel("Hits at cosine ≥ 0.7")
ax.legend(handles=[Patch(fc=MID, ec=MID, label="With structure"), Patch(fc="white", ec=MID, hatch="//////", label="No structure")], loc="center right", frameon=False, bbox_to_anchor=(1.03, 0.42), title="Top bar: correct structure present\nBottom bar: correct structure removed", alignment="left")

def labels_by_class(ax, cond, title):
    clean(ax); s = d[(d.condition == cond) & d.hit]
    for i, c in enumerate(ORDER):
        g = s[s.cls == c]; left = 0
        for lab, col in LAB:
            n = (g.label == lab).sum(); ax.barh(-i, n, left=left, color=col, height=0.7, lw=0); left += n
        n = (g.label == "Structure unknown").sum(); ax.barh(-i, n, left=left, color="white", edgecolor=MID, hatch="//////", height=0.7, lw=0.4)
        ax.text(len(g) + 1.2, -i, f"{len(g)}", va="center", fontsize=7, color=INK)
    ax.set_yticks([-i for i in range(len(ORDER))]); ax.set_yticklabels([SHORT[c] for c in ORDER]); ax.set_xlabel("Lipids with a library hit")
    ax.set_title(title, loc="left", fontsize=7, pad=3)

ax = fig.add_subplot(gs[0, 1]); panel(ax, "b"); labels_by_class(ax, "present", "Correct structure present")
ax.set_xlim(0, 56)
ax.legend(handles=[Patch(fc=BLUE, label="Consistent"), Patch(fc=GREY, label="Inconclusive"), Patch(fc=RED, label="Inconsistent"), Patch(fc="white", ec=MID, hatch="//////", label="Structure unknown")], loc="lower right", frameon=False, bbox_to_anchor=(1.03, 0.0), handlelength=1.2)
ax = fig.add_subplot(gs[1, 0]); panel(ax, "c"); labels_by_class(ax, "absent", "Correct structure removed")
ax.set_xlim(0, 56)
# d: authentic standards
ax = fig.add_subplot(gs[1, 1]); panel(ax, "d"); clean(ax)
s = pd.read_csv(HERE.parent / "lipid_standards/evaluation_per_standard.csv"); s["hit"] = s.hit.astype(bool)
h = s[s.hit]
steps = [("Listed standards", 57, "white"), ("Assigned to a feature", len(s), "white"), ("Library hit", len(h), "white")]
for i, (nm, n, _) in enumerate(steps):
    ax.barh(-i, n, color=MID, height=0.7, lw=0); ax.text(n + 1, -i, f"{n}", va="center", fontsize=7, color=INK)
left = 0
for lab, col in LAB:
    n = (h.label == lab).sum()
    ax.barh(-3.1, n, left=left, color=col, height=0.7, lw=0); left += n
n = (h.label == "Structure unknown").sum(); ax.barh(-3.1, n, left=left, color="white", edgecolor=MID, hatch="//////", height=0.7, lw=0.4)
ax.text(len(h) + 1, -3.1, f"{len(h)}", va="center", fontsize=7, color=INK)
ax.set_yticks([0, -1, -2, -3.1]); ax.set_yticklabels(["Listed", "Assigned", "Library hit", "Labels"])
ax.set_xlim(0, 66); ax.set_xlabel("Count")
ax.set_title("Authentic lipid standards (standard \u00d7 mode)", loc="left", fontsize=7, pad=3)

# e, f: mirror plots
def peaks_of(lib, spectrum_id):
    for hd, pk in read_mgf(LIBS / lib, peaks=True):
        if hd.get("SPECTRUMID") == spectrum_id: return np.array(pk, float)
    return None
def qpeaks(i):
    for hd, pk in read_mgf(HERE / "queries.mgf", peaks=True):
        if hd.get("SCANS") == str(i): return np.array(pk, float)
local = {p.name for p in LIBS.glob("*.mgf")}
qd = q.set_index("query")
def pick(cond, **crit):
    s = d[(d.condition == cond) & d.hit]
    for k, v in crit.items(): s = s[s[k] == v]
    best = None
    for r in s.itertuples():
        g = conds[cond][conds[cond].scan == r.query].sort_values("cos", ascending=False)
        if not len(g): continue
        t = g.iloc[0]
        if t.library_filename not in local: continue
        if str(t.NAME).startswith("Candidate") or (crit.get("label") == "Consistent evidence" and not r.app_formula): continue
        if best is None or t.cos > best[1].cos: best = (r, t)
    return best
ex1 = pick("absent", label="Consistent evidence", cls="fatty acid", app_has_structure=True)
ex2 = pick("present", label="Structure unknown", cls="glycerophospholipid", chain_resolved=True)
def mirror(ax, ex, letter, note):
    panel(ax, letter); clean(ax)
    r, t = ex
    a = qpeaks(r.query); b = peaks_of(t.library_filename, t.SPECTRUMID)
    a = a[a[:, 0] > 40]; b = b[b[:, 0] > 40]
    a = a.copy(); b = b.copy(); a[:, 1] /= a[:, 1].max(); b[:, 1] /= b[:, 1].max()
    matched = lambda mz, other: np.any(np.abs(other[:, 0] - mz) <= 0.02)
    for mz, it in a: ax.vlines(mz, 0, it, color=BLUE if matched(mz, b) else GREY, lw=0.8)
    for mz, it in b: ax.vlines(mz, 0, -it, color=BLUE if matched(mz, a) else GREY, lw=0.8)
    ax.axhline(0, color=INK, lw=0.5); ax.set_ylim(-1.45, 1.45); ax.set_xlabel("m/z"); ax.set_ylabel("Relative intensity")
    ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.set_yticklabels(["1", "0.5", "0", "0.5", "1"])
    qn = qd.at[r.query, "name"].replace("Spectral Match to ", ""); qn = qn if len(qn) <= 30 else qn[:28] + "\u2026"
    hn = str(t.NAME).replace(" [M+H]+", ""); hn = hn if len(hn) <= 26 else hn[:24] + "\u2026"
    ax.text(0.99, 0.97, f"Query: {qn}", transform=ax.transAxes, va="top", ha="right", fontsize=7, color=INK)
    ax.text(0.99, 0.03, f"Hit: {hn}", transform=ax.transAxes, va="bottom", ha="right", fontsize=7, color=INK)
    ax.set_title(f"{note}\n(cosine {t.cos:.2f}; hit from {t.library_filename.replace('.mgf', '')})", loc="left", fontsize=7, pad=3)
mirror(fig.add_subplot(gs[2, 0]), ex1, "e", "Wrong isomer labeled consistent")
mirror(fig.add_subplot(gs[2, 1]), ex2, "f", "High cosine, hit without structure")
for ext in ("svg", "png"): fig.savefig(HERE / f"figures/lipid_SI_figure.{ext}", dpi=300 if ext == "png" else None, facecolor="white")
print("examples:", [(e[0].query, e[0].label, e[1].NAME[:40], e[1].library_filename, round(e[1].cos, 3)) for e in (ex1, ex2)])

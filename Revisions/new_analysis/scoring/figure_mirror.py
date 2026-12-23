"""Mirror plots of isomers the library matches do not separate (SI). Run from this folder.

Each case was checked: the searched spectrum comes from that standard's own file or pool.
Library spectra are fetched once from the GNPS USI resolver and cached in mirror_library_spectra.json.
"""
import csv, io, json, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

matplotlib.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"],
                            "font.size": 7, "svg.fonttype": "none", "axes.linewidth": 0.7})
# mode, feature, standard, standard SMILES, annotation, library match name, panel score
CASES = [
    ("pos", 296, "2′,3′-Cyclic AMP", "ADENOSINE 2',3'-CYCLIC PHOSPHATE", "3′,5′-Cyclic AMP", "3',5' cyclic AMP [M+H]+"),
    ("pos", 131, "Homoserine", "HOMOSERINE", "Threonine", "L-threonine [M+H]+"),
    ("neg", 230, "5-Methylcytidine", "5-METHYLCYTIDINE", "2′-C-Methylcytidine", "2'-C-methylcytidine [M+HCOOH-H]-"),
]
src = Path("evaluate.py").read_text()
ns = {}
exec(src.split("# ---------- truth units ----------")[0], ns)
smiles_of = {r["PRIMARY_NAME"]: r["SMILES"] for r in ns["by_id"].values()} if "by_id" in ns else {}
scores = pd.read_csv("per_standard_results.csv")
cache_file = Path("mirror_library_spectra.json")
cache = json.loads(cache_file.read_text()) if cache_file.exists() else {}

def query_peaks(mode, feature):
    for block in open(f"inputs/{mode}_aligned_features_filled.mgf").read().split("BEGIN IONS"):
        if re.search(rf"^FEATURE_ID={feature}$", block, re.M):
            return [tuple(map(float, l.split()[:2])) for l in block.splitlines() if re.match(r"^\d", l)]
    raise KeyError(feature)

def library_match(mode, feature, name):
    rows = csv.DictReader(open(f"inputs/{mode}_merged_feature_library_search_results.tsv"), delimiter="\t")
    rows = [r for r in rows if int(r["query_scan"]) == feature]
    key = lambda r: Chem.MolToInchiKey(Chem.MolFromSmiles(r["SMILES"]))[:14] if Chem.MolFromSmiles(r["SMILES"]) else None
    wanted = {key(r) for r in rows if r["NAME"].strip() == name}
    hits = [r for r in rows if key(r) in wanted]   # best match of the selected planar structure
    return max(hits, key=lambda r: float(r["cosine"]))

def library_peaks(usi):
    if usi not in cache:
        r = requests.get("https://metabolomics-usi.gnps2.org/json/", params={"usi1": usi}, timeout=120)
        r.raise_for_status()
        cache[usi] = r.json()["peaks"]
        cache_file.write_text(json.dumps(cache))
    return cache[usi]

def structure(smiles):
    d = rdMolDraw2D.MolDraw2DCairo(900, 640)
    o = d.drawOptions(); o.useBWAtomPalette(); o.bondLineWidth = 5; o.minFontSize = 40; o.maxFontSize = 44
    rdMolDraw2D.PrepareAndDrawMolecule(d, Chem.MolFromSmiles(smiles)); d.FinishDrawing()
    return plt.imread(io.BytesIO(d.GetDrawingText()), format="png")

fig = plt.figure(figsize=(7.0, 6.6))
rows = fig.subfigures(3, 1, hspace=0)
for letter, sub, (mode, feature, std, key, ann, libname) in zip("abc", rows, CASES):
    hit = library_match(mode, feature, libname)
    row = scores[(scores.libs == "all") & (scores["mode"] == mode) & (scores["name"] == key)].iloc[0]
    assert int(row.feature) == feature and row.app_name == libname
    g = sub.add_gridspec(1, 3, width_ratios=[2.6, 1, 1], left=0.08, right=0.99, top=0.84, bottom=0.17, wspace=0.08)
    ax = sub.add_subplot(g[0])
    xmax = float(hit["query_precursor_mz"])
    q, l = query_peaks(mode, feature), library_peaks(hit["USI"])
    for peaks, sign, color in ((q, 1, "black"), (l, -1, "#1f5f99")):
        top = max(i for _, i in peaks)
        keep = [(m, 100 * i / top) for m, i in peaks if i / top >= 0.01]
        ax.vlines([m for m, _ in keep], 0, [sign * i for _, i in keep], color=color, lw=0.9)
        labelled = []
        for m, i in sorted(keep, key=lambda p: -p[1]):
            if len(labelled) == 4 or any(abs(m - x) < 0.07 * xmax for x in labelled): continue
            labelled.append(m)
            ax.text(m, sign * (i + 3), f"{m:.3f}", ha="center", va="bottom" if sign > 0 else "top", fontsize=5.5, color=color)
    ax.axhline(0, color="black", lw=0.6); ax.set_xlim(40, xmax + 15); ax.set_ylim(-128, 128)
    ax.set_yticks([-100, -50, 0, 50, 100], ["100", "50", "0", "50", "100"])
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylabel("Relative intensity (%)"); ax.set_xlabel("m/z", labelpad=1)
    ax.set_title(f"{std} annotated as {ann.replace('Threonine', 'threonine')}   "
                 f"cosine {float(hit['cosine']):.2f}, {int(float(hit['matched_peaks']))} matched peaks, score {row.score:.1f}", pad=3, loc="left")
    for k, (label, smi, color) in enumerate((("Standard: " + std, smiles_of[key], "black"),
                                              ("Annotation: " + ann, hit["SMILES"], "#1f5f99")), 1):
        a = sub.add_subplot(g[k]); a.imshow(structure(smi), interpolation="antialiased"); a.axis("off")
        a.set_title(label, fontsize=6.5, color=color, pad=1)
    sub.text(0.005, 0.97, letter, fontsize=11, fontweight="bold", va="top")
fig.savefig("R1_Figure_S2_mirror.svg", dpi=600)
fig.savefig("R1_Figure_S2_mirror.png", dpi=600)

"""Compare the app's scores of the XCMS export with the injected standards (rules: protocol.md).
Usage: python -I -B evaluate.py <dir with the export and scores.csv>"""
import csv, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Descriptors import ExactMolWt
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent; inp = Path(sys.argv[1]).resolve()
big, unch = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())

def neutral(smiles):
    m = Chem.MolFromSmiles(str(smiles).split()[0])
    return None if m is None else unch.uncharge(big.choose(m))

def planar(smiles="", inchi=""):
    m = Chem.MolFromSmiles(smiles) if smiles else None
    if m is None and inchi.startswith("InChI="): m = Chem.MolFromInchi(inchi)
    if m is None: return None
    m = unch.uncharge(big.choose(m)); Chem.RemoveStereochemistry(m)
    return Chem.MolToInchiKey(m).split("-")[0] or None

pm = pd.read_excel(HERE.parent / "MSMLS_lib/data/ground_truth/2025-01-15_msmls-platemap-lot-230-13_EB.xlsx")
pm.columns = [c.strip() for c in pm.columns]
smiles_of = {norm(n): s for n, s in zip(pm.PRIMARY_NAME, pm.SMILES)}

ft = pd.read_csv(inp / "feature_table.csv")
source, fid = {}, None
for line in open(inp / "query_spectra.mgf"):
    if line.startswith("FEATURE_ID="): fid = line.strip().split("=", 1)[1]
    elif line.startswith("SOURCE_FILE="): source[fid] = line.strip().split("=", 1)[1]
hits = pd.read_csv(inp / "library_matches.csv", keep_default_na=False, dtype=str)
scores = pd.read_csv(inp / "scores.csv").set_index("scan")

rows = []
for path in (HERE / "files_analysed.txt").read_text().split("\n"):
    if not path: continue
    col = path[4:]
    name = re.sub(r"^[A-H]\d{1,2}[-_]", "", col[:-6])
    smi = smiles_of.get(norm(name)) or smiles_of.get(norm(re.sub(r"_\d\d$", "", name)))
    r = dict(file=col, standard=name, status="", feature="")
    rows.append(r)
    if smi is None: r["status"] = "name not in plate map"; continue
    M = ExactMolWt(neutral(smi)); targets = [M + 1.007276, M + 22.989218]
    near = np.zeros(len(ft), bool)
    for t in targets: near |= (np.abs(ft.mzmed - t) / t * 1e6 <= 10).values
    area = ft[col].fillna(0).values * near
    if area.max() <= 0: r["status"] = "no feature"; continue
    f = ft.feature_id.iloc[area.argmax()]; r["feature"] = f
    if f not in source: r["status"] = "no MS/MS"; continue
    if source[f] != col: r["status"] = "spectrum from another run"; continue
    if f not in scores.index: r["status"] = "no library hit"; continue
    truth = planar(smiles=smi)
    h = hits[hits.feature_id == f].copy(); h["s"] = h.score.astype(float)
    top = h.sort_values("s", ascending=False, kind="stable").iloc[0]
    s = scores.loc[f]
    r.update(status="scored", label=s.confidence_label, score=s.confidence_score, truth=truth,
             app=s.structure_key, app_correct=s.structure_key == truth, top_correct=planar(top.smiles, top.inchi) == truth)

d = pd.DataFrame(rows); d.to_csv(inp / "per_standard.csv", index=False)
out = [f"runs: {len(d)}", d.status.value_counts().to_string()]
s = d[d.status == "scored"]
if len(s):
    out += [f"correct planar structure, app: {int(s.app_correct.sum())} of {len(s)}",
            f"correct planar structure, highest score hit: {int(s.top_correct.sum())} of {len(s)}",
            "standards by label (correct / total):",
            s.groupby("label").app_correct.agg(["sum", "count"]).to_string()]
out += [f"all features with hits: {len(scores)} of {len(ft)}", scores.confidence_label.value_counts().to_string()]
(inp / "summary.txt").write_text("\n".join(out) + "\n"); print("\n".join(out))

"""Assign features to listed lipid standards by precursor mass only (rules: protocol.md). No library result is opened.

Run: python -I -B assign.py   (needs rdkit). Writes assignment_{pos,neg}.csv and assignment_summary.txt.
"""
import csv, re
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
H, NH4, NA, HCOO, CH3COO, E = 1.007276, 18.033823, 22.989218, 44.998201, 59.013851, 0.000549
ADDUCTS = {"pos": {"[M+H]+": H, "[M+NH4]+": NH4, "[M+Na]+": NA},
           "neg": {"[M-H]-": -H, "[M+HCOO]-": HCOO, "[M+CH3COO]-": CH3COO}}
PPM = 10

std = [r for r in csv.DictReader(open(HERE / "lipid_standards_MTBLS1861.csv")) if not r["deuterated"]]
for r in std:
    m = Chem.MolFromSmiles(r["smiles"]) or Chem.MolFromInchi(r["inchi"])
    m = max(Chem.GetMolFrags(m, asMols=True), key=lambda f: f.GetNumHeavyAtoms())
    r["mass"] = Descriptors.ExactMolWt(m) - Chem.GetFormalCharge(m) * (H - E)  # neutral monoisotopic mass
lines = []
for mode in ("pos", "neg"):
    feats, head = [], {}
    for line in open(HERE / mode / "features.mgf"):
        line = line.strip()
        if line == "BEGIN IONS": head = {}
        elif "=" in line and not line[0].isdigit(): k, v = line.split("=", 1); head[k] = v
        elif line == "END IONS" and "FEATURE_ID" in head:  # records without it are empty placeholders for features without MS/MS
            feats.append(dict(feature=int(head["FEATURE_ID"]), mz=float(head["PEPMASS"]), file=head["SOURCE_FILE"], rt=float(head["RTINSECONDS"]) / 60, ce=head.get("COLLISION_ENERGY", "")))
    f = pd.DataFrame(feats)
    areas = pd.read_csv(HERE / mode / "areas.csv", usecols=lambda c: c == "row ID" or c.endswith("Peak area"))
    area = areas.set_index("row ID").max(axis=1)
    f["area"] = f.feature.map(area)
    rows, n_none, n_multi, n_one = [], 0, 0, 0
    for r in f.itertuples():
        hits = [(s["name_as_reported"], s["formula"], s["smiles"], a) for s in std for a, d in ADDUCTS[mode].items()
                if abs(r.mz - (s["mass"] + d)) / r.mz * 1e6 <= PPM]
        if not hits: n_none += 1; continue
        if len({h[1] + h[2] for h in hits}) > 1: n_multi += 1; continue
        n_one += 1
        rows.append(dict(feature=r.feature, mz=r.mz, rt_min=round(r.rt, 3), file=r.file, area=r.area, ce=r.ce, standard=hits[0][0], formula=hits[0][1], smiles=hits[0][2], adducts="|".join(sorted({h[3] for h in hits}))))
    d = pd.DataFrame(rows)
    one = d.sort_values(["area", "feature"], ascending=[False, True]).drop_duplicates("formula") if len(d) else d
    # the standard is identified by structure; several entries with the same formula are kept apart by SMILES
    one = d.sort_values(["area", "feature"], ascending=[False, True]).drop_duplicates("smiles") if len(d) else d
    one.sort_values("feature").to_csv(HERE / f"assignment_{mode}.csv", index=False)
    lines.append(f"{mode}: features with MS/MS {len(f)} | no listed standard {n_none} | exactly one {n_one} | several {n_multi} | standards assigned (one feature each) {len(one)} of {len(std)} listed")
(HERE / "assignment_summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

"""Summarize the pilot. Run: python -I analyze.py
Definitions were fixed before scoring:
  correct    annotation's planar InChIKey block equals the query's (never for decoys)
  unassessed annotation without a structure
  flagged    checker: class other than "Consistent evidence"
             top cosine < 0.9
             top cosine < 0.9 or fewer than 6 matched peaks
             gap to the best hit with a different structure < 0.05
Baselines annotate with the top-cosine hit.
"""
import re
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA, RESULTS

read = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False)
variants, queries, scores = read(RESULTS / "variants.tsv"), read(RESULTS / "queries.tsv"), read(RESULTS / "scores.tsv")
hits = read(DATA / "hits_top10.tsv.gz")
removed = variants[variants.variant == "unchanged"].assign(variant="correct_removed", expected="not consistent")
cases = pd.concat([variants[variants.note == ""], removed])
d = cases.merge(scores, on=["variant", "scan"], how="left")
d["label"] = d.label.fillna("No match").replace("", "No match")
truth = queries.set_index("query").key


def status(key, truth_key):
    if key in ("", "UNKNOWN_STRUCTURE"):
        return "unassessed"
    return "correct" if key == truth_key else "wrong"


d["status"] = [("none" if r.label == "No match" else
                status(r.structure_key, "" if r.variant == "correct_removed" else r.truth_key))
               for r in d.itertuples()]
ORDER = ["unchanged", "noise_50", "noise_200", "jitter_30", "dropout_25", "dropout_50", "precursor_7ppm",
         "precursor_20ppm", "fragment_0.01Da", "chimera_75_25", "chimera_50_50", "decoy", "correct_removed"]


def classes(col):
    rows = []
    for (arm, v), g in d.groupby(["arm", "variant"]):
        n = lambda s, lab: int(((g.status == s) & (g[col] == lab)).sum()) if len(g) else 0
        row = dict(arm=arm, variant=v, n=len(g), no_match=int((g.status == "none").sum()),
                   unassessed=int((g.status == "unassessed").sum()))
        for s in ("correct", "wrong"):
            row[s] = int((g.status == s).sum())
            for lab, short in (("Consistent evidence", "consistent"), ("Inconclusive", "inconclusive"),
                               ("Inconsistent evidence", "inconsistent")):
                row[f"{s}_{short}"] = n(s, lab)
        rows.append(row)
    t = pd.DataFrame(rows)
    t["order"] = t.variant.map(ORDER.index)
    return t.sort_values(["arm", "order"]).drop(columns="order")


d["label_for_classes"] = d.label
d.loc[d.label_gaussian.isna(), "label_gaussian"] = "No match"
step, gauss = classes("label"), classes("label_gaussian")
step.to_csv(RESULTS / "classes_by_variant.tsv", sep="\t", index=False)
gauss.to_csv(RESULTS / "classes_by_variant_gaussian.tsv", sep="\t", index=False)

# ---- checker against simple baselines ---------------------------------------
top = []
for (v, scan), g in hits.groupby(["variant", "scan"], sort=False):
    f = g.iloc[0]
    other = g[(g.key != "") & (g.key != f.key)]
    gap = f.cosine - other.cosine.max() if len(other) else 1.0
    top.append(dict(variant=v, scan=scan, top_key=f.key, top_cos=f.cosine, top_peaks=f.matched_peaks, gap=gap,
                    near_identical=int((g.cosine >= 0.999).sum())))
d = d.merge(pd.DataFrame(top), on=["variant", "scan"], how="left")
m = d[d.status != "none"].copy()
m["top_status"] = [status(r.top_key, "" if r.variant == "correct_removed" else r.truth_key) for r in m.itertuples()]
methods = {
    "checker: not consistent": ("status", m.label != "Consistent evidence"),
    "checker: inconsistent only": ("status", m.label == "Inconsistent evidence"),
    "top cosine < 0.9": ("top_status", m.top_cos < 0.9),
    "cosine < 0.9 or peaks < 6": ("top_status", (m.top_cos < 0.9) | (m.top_peaks < 6)),
    "top-two structure gap < 0.05": ("top_status", m.gap < 0.05),
}
rows = []
for scope, sel in [("all variants", m.variant != ""), *[(v, m.variant == v) for v in ORDER]]:
    for arm in ("main", "lipid"):
        s = sel & (m.arm == arm)
        for name, (col, flag) in methods.items():
            wrong, right = s & (m[col] == "wrong"), s & (m[col] == "correct")
            rows.append(dict(scope=scope, arm=arm, method=name, wrong=int(wrong.sum()),
                             wrong_flagged=int((wrong & flag).sum()), correct=int(right.sum()),
                             correct_flagged=int((right & flag).sum())))
comp = pd.DataFrame(rows)
comp.to_csv(RESULTS / "baseline_comparison.tsv", sep="\t", index=False)


# ---- lipid levels -------------------------------------------------------------
def lipid(smiles="", name=""):
    """(class, sum composition, sorted chains) from a structure, else from shorthand in the name."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is not None:
        has = lambda p: mol.HasSubstructMatch(Chem.MolFromSmarts(p))
        if not has("[PX4]"):
            cls = "no phosphate"
        elif has("[PX4]OCC[N+](C)(C)C"):
            cls = "PC"
        elif has("[PX4]OCC([NX3,NX4+])C(=O)[OX2,OX1-]"):
            cls = "PS"
        elif has("[PX4]OCC[NX3,NX4+;!$(N(C)C)]"):
            cls = "PE"
        elif has("[PX4]OC1C(O)C(O)C(O)C(O)C1O"):
            cls = "PI"
        elif has("[PX4]OCC(O)CO"):
            cls = "PG"
        else:
            cls = "other phospholipid"
        chains = []
        for o, c, _, r in mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=O)[#6]")):
            seen, stack = {c}, [r]
            while stack:
                a = stack.pop()
                if a in seen or mol.GetAtomWithIdx(a).GetSymbol() != "C":
                    continue
                seen.add(a)
                stack += [x.GetIdx() for x in mol.GetAtomWithIdx(a).GetNeighbors()]
            db = sum(1 for b in mol.GetBonds() if b.GetBondTypeAsDouble() == 2
                     and b.GetBeginAtomIdx() in seen and b.GetEndAtomIdx() in seen)
            chains.append((len(seen), db))
        if chains:
            return cls, (sum(c for c, _ in chains), sum(b for _, b in chains)), tuple(sorted(chains))
        return cls, None, None
    x = re.search(r"\b(L?P[CESGIA])\s*\(?\s*(\d+):(\d+)(?:[_/](\d+):(\d+))?", name)
    if not x:
        return None, None, None
    cls = x.group(1).lstrip("L")
    chains = [(int(x.group(2)), int(x.group(3)))]
    if x.group(4):
        chains.append((int(x.group(4)), int(x.group(5))))
    real = [c for c in chains if c[0]]
    total = (sum(c for c, _ in real), sum(b for _, b in real))
    return cls, total, tuple(sorted(real)) if x.group(4) else None


# Unchanged spectra only. Ether lipids are left out: the parser reads acyl chains only.
rows = []
for r in d[(d.arm == "lipid") & (d.variant == "unchanged") & (d.status != "none")].itertuples():
    q = queries.set_index("query").loc[r.query]
    head = q["name"].split(" - ")[0]
    if "O-" in head or "-O(" in head:
        continue
    t = lipid(q.smiles, q["name"])
    a = lipid(r.winner_smiles, r.winner_name or r.top_compound)
    ok = {"1 class": a[0] == t[0]}
    ok["2 sum composition"] = ok["1 class"] and a[1] == t[1]
    ok["3 chains"] = ok["2 sum composition"] and a[2] == t[2]
    for level, good in ok.items():
        rows.append(dict(query=r.query, level=level, agrees=bool(good), label=r.label))
lt = pd.DataFrame(rows)
summary = lt.groupby(["level", "agrees", "label"]).size().unstack(fill_value=0)
summary.to_csv(RESULTS / "lipid_levels.tsv", sep="\t")
d.drop(columns="label_for_classes").to_csv(RESULTS / "cases.tsv", sep="\t", index=False)

u = d[d.variant == "unchanged"]
print(step.to_string(index=False))
print("\nGaussian penalty\n", gauss.to_string(index=False))
print("\n", comp[comp.scope == "all variants"].to_string(index=False))
print("\nlipid levels (unchanged spectra, ether lipids excluded)\n", summary.to_string())
print("\nunchanged queries with a hit at cosine >= 0.999:", int((u.near_identical > 0).sum()), "of", len(u))

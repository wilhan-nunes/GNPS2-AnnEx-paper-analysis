"""Evaluate the web app on the glucuronide reaction library against the expected-compound lists.

Follows the method agreed for the revision, except that "Structure unknown" features stay a
separate class. Primary analysis: one feature per compound (the one with the largest peak area in its sample).
Sensitivity analysis: all matched features, each weighted 1/n within its compound.
Run from the repository root of this analysis: python -I -B glucuronide_dataset/scripts/evaluate.py
"""
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
LISTS = ROOT.parent / "Revisions/new_analysis_jeonging"
PROTON, SEED, N_BOOT = 1.007276, 20261207, 2000
LABELS = ["Consistent evidence", "Inconclusive", "Inconsistent evidence", "Structure unknown"]


@lru_cache(maxsize=None)
def structure(smiles, inchi=""):
    """(planar InChIKey block, neutral formula, neutral monoisotopic mass) or None."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None and inchi.startswith("InChI="):
        mol = Chem.MolFromInchi(inchi)
    if mol is None:
        return None
    mol = max(Chem.GetMolFrags(mol, asMols=True), key=lambda f: f.GetNumHeavyAtoms())  # drop water, counter-ions
    if not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        return None  # inorganic rows in the compound lists ([H+], [Na+], water, ...)
    q = Chem.GetFormalCharge(mol)
    formula = re.sub(r"[+-]\d*$", "", rdMolDescriptors.CalcMolFormula(mol))
    if q:
        n = int((re.search(r"H(\d*)", formula) or [0, "0"])[1] or 1)
        formula = re.sub(r"H\d*", f"H{n - q}" if n - q != 1 else "H", formula, count=1)
    mass = Descriptors.ExactMolWt(mol) - q * PROTON
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return Chem.MolToInchiKey(flat)[:14], formula, mass


def base_name(name):
    name = re.sub(r"\((known isomers|isobaric)[^)]*\)", "", str(name))
    name = re.sub(r"_(str|iso)\d+", "", name)
    return re.sub(r"\s+", " ", name).strip().lower()


def hit_name(name):
    name = re.sub(r"\((known isomers|isobaric)[^)]*\)", "", str(name))
    name = re.sub(r"\[M[^\]]*\]\d?[+-]?", "", name)
    name = re.sub(r"Spectral Match to |\s+from NIST14|\(Parent\)|_(str|iso)\d+", "", name)
    return re.sub(r"[^a-z0-9]", "", name.lower())


def sources(path):
    out, head = {}, {}
    for line in open(path):
        if "=" in line and not line[0].isdigit():
            k, v = line.rstrip().split("=", 1)
            head[k] = v
        elif line.startswith("END IONS"):
            out[int(head["SCANS"])] = (head.get("SOURCE_FILE", ""), float(head["PEPMASS"].split()[0]))
            head = {}
    return out


def evaluate(mode, listname, sign):
    h = pd.read_csv(ROOT / f"data/task/{mode}_library.tsv", sep="\t", low_memory=False, index_col=False,
                    keep_default_na=False)
    s = pd.read_csv(ROOT / f"data/{mode}_scores.csv").set_index("scan")
    lst = pd.read_csv(LISTS / f"All_list_glucuronide_For_Library_generation_Workflow_{listname}_20261030_Final.csv",
                      encoding="utf-8-sig")
    # two compounds (4-nitrobenzoic acid, nifedipine) are listed with a malformed nitro group, [N+](=O)O
    lst["SMILES"] = lst.SMILES.str.replace(r"\[N\+\]\(=O\)O(?=$|\))", "[N+](=O)[O-]", regex=True)
    expected = {}
    for r in lst.itertuples():
        st = structure(r.SMILES)
        if st:
            expected.setdefault(r.unique_sample_id.lower(), []).append(
                dict(compound=(base_name(r.compound_name), st[1]), name=r.compound_name, key=st[0],
                     formula=st[1], ion=st[2] + sign * PROTON))
    info = sources(ROOT / f"data/task/{mode}.mgf")
    st = [structure(sm if sm not in ("N/A", "nan") else "", ic if ic.startswith("InChI") else "InChI=" + ic)
          for sm, ic in zip(h.SMILES.astype(str), h.INCHI.astype(str))]
    h["key"] = [x[0] if x else "" for x in st]
    h["formula"] = [x[1] if x else "" for x in st]
    h["plain"] = h.NAME.map(hit_name)
    single = h[h.formula != ""].groupby("plain").formula.agg(lambda f: f.iloc[0] if f.nunique() == 1 else "")
    h.loc[h.formula == "", "formula"] = h.loc[h.formula == "", "plain"].map(single).fillna("")
    h = h.sort_values(["query_scan", "cosine", "matched_peaks"], ascending=[True, False, False])

    rows, n_matched = [], 0
    for scan, g in h.groupby("query_scan"):
        source, mz = info[scan]
        cand = [e for e in expected.get(source.lower(), []) if e["ion"] > 0 and abs(mz - e["ion"]) / e["ion"] * 1e6 <= 10]
        if not cand:
            continue
        n_matched += 1
        if len({e["compound"] for e in cand}) > 1:
            continue
        truth = cand[0]
        keys = {e["key"] for e in cand}
        names = {hit_name(e["name"]) for e in cand}

        def judge(hit):
            if hit.formula:
                return hit.formula == truth["formula"], hit.key in keys
            ok = hit.plain in names or (hit.ADDUCT == ("[M+H]+" if sign > 0 else "[M-H]-") and
                                        abs(float(hit.library_precursor_mz) - truth["ion"]) / truth["ion"] * 1e6 <= 10)
            return ok, False

        a = s.loc[scan]
        mine = g[g.key == a.structure_key]
        if not len(mine):
            mine = g[g.plain == hit_name(a.top_compound)]
        if not len(mine) and a.structure_key == "UNKNOWN_STRUCTURE":
            mine = g[g.key == ""]  # app's cleaned name differs: take the best structure-less hit
        assert len(mine), (mode, scan, a.top_compound, a.structure_key)
        top = g.iloc[0]
        app_hit = next(mine.itertuples())
        top_hit = next(g.itertuples())
        other = g[(g.key != "") & (g.key != app_hit.key)]
        lenient, strict = judge(app_hit)
        tl, ts = judge(top_hit)
        pool = [judge(x) for x in g.itertuples()]
        rows.append(dict(mode=mode, scan=scan, compound="|".join(truth["compound"]), truth_name=truth["name"],
                         truth_keys=";".join(sorted(keys)), truth_mz=round(truth["ion"], 6),
                         app_name=a.top_compound, app_adduct=app_hit.ADDUCT, score=a.confidence_score,
                         label=a.confidence_label, app_formula=lenient, app_exact=strict, top_formula=tl,
                         top_exact=ts, pool_formula=any(p[0] for p in pool), pool_exact=any(p[1] for p in pool),
                         f_app=100 - a.confidence_score, f_cosine=1 - mine.cosine.max(),
                         f_gap=-(mine.cosine.max() - other.cosine.max()) if len(other) else -1.0))
    d = pd.DataFrame(rows)
    path = ROOT / f"data/task/{mode}_areas.csv"
    columns = pd.read_csv(path, nrows=0).columns
    wanted = {info[x][0].lower() + " peak area" for x in d.scan}
    use = ["row ID"] + [c for c in columns if c.lower() in wanted]
    areas = pd.read_csv(path, usecols=use).set_index("row ID")
    areas.columns = [c.lower() for c in areas.columns]
    d["area"] = [areas.at[x, info[x][0].lower() + " peak area"] for x in d.scan]
    print(f"{mode}: features scored {len(s)}, matched to an expected compound {n_matched}, single candidate {len(d)}, "
          f"compounds {d.compound.nunique()}")
    return d


def auc(flag, wrong, w):
    order = np.argsort(-flag, kind="stable")
    f, x, w = flag[order], wrong[order], w[order]
    last = np.r_[f[1:] != f[:-1], True]
    tpr = np.r_[0, np.cumsum(w * x)[last] / (w * x).sum()]
    fpr = np.r_[0, np.cumsum(w * ~x)[last] / (w * ~x).sum()]
    return np.trapz(tpr, fpr)


def main():
    every = pd.concat([evaluate("pos", "POS", 1), evaluate("neg", "Neg", -1)], ignore_index=True)
    one = every.sort_values(["area", "scan"], ascending=[False, True]).drop_duplicates(["mode", "compound"]).copy()
    one["w"] = 1.0
    every["w"] = 1 / every.groupby(["mode", "compound"]).scan.transform("size")
    one.sort_values(["mode", "scan"]).to_csv(ROOT / "data/evaluation_per_compound.csv", index=False)
    every.to_csv(ROOT / "data/evaluation_per_feature.csv", index=False)
    for suffix, d in (("", one), ("_all_features", every)):
        print(f"\n#### {'one feature per compound' if not suffix else 'all features, averaged'}")
        report(d, suffix)


def report(d, suffix):
    acc, tiers, flags = [], [], []
    rng = np.random.default_rng(SEED)
    for mode, t in d.groupby("mode", sort=False):
        W = t.w.sum()
        for col in ("app_formula", "top_formula", "pool_formula", "app_exact", "top_exact", "pool_exact"):
            acc.append(dict(mode=mode, measure=col, compounds=round(W), correct=round((t.w * t[col]).sum(), 1),
                            percent=round(100 * (t.w * t[col]).sum() / W, 1)))
        for level in ("formula", "exact"):
            for lab in LABELS:
                g = t[t.label == lab]
                if len(g):
                    tiers.append(dict(mode=mode, level=level, label=lab, compounds=round(g.w.sum(), 1),
                                      percent_correct=round(100 * (g.w * g[f"app_{level}"]).sum() / g.w.sum(), 1)))
            k = t[t.label != "Structure unknown"]
            wrong, w = ~k[f"app_{level}"].to_numpy(bool), k.w.to_numpy()
            flagged = (k.label != "Consistent evidence").to_numpy()
            comps = k["compound"].to_numpy()
            index = [np.flatnonzero(comps == c) for c in np.unique(comps)]
            draws = [np.concatenate([index[i] for i in rng.integers(0, len(index), len(index))])
                     for _ in range(N_BOOT)]
            row = dict(mode=mode, level=level, wrong=round((w * wrong).sum(), 1), correct=round((w * ~wrong).sum(), 1),
                       wrong_flagged_pct=round(100 * (w * (wrong & flagged)).sum() / (w * wrong).sum(), 1),
                       correct_flagged_pct=round(100 * (w * (~wrong & flagged)).sum() / (w * ~wrong).sum(), 1))
            boots = {}
            for m in ("app", "cosine", "gap"):
                fl = k[f"f_{m}"].to_numpy(float)
                row[f"auc_{m}"] = round(auc(fl, wrong, w), 3)
                boots[m] = np.array([auc(fl[i], wrong[i], w[i]) if wrong[i].any() and (~wrong[i]).any() else np.nan
                                     for i in draws])
                row[f"auc_{m}_lo"], row[f"auc_{m}_hi"] = np.nanpercentile(boots[m], [2.5, 97.5]).round(3)
            for m in ("cosine", "gap"):
                lo, hi = np.nanpercentile(boots["app"] - boots[m], [2.5, 97.5])
                row[f"app_minus_{m}"] = round(row["auc_app"] - row[f"auc_{m}"], 3)
                row[f"app_minus_{m}_lo"], row[f"app_minus_{m}_hi"] = round(lo, 3), round(hi, 3)
            flags.append(row)
    acc, tiers, flags = map(pd.DataFrame, (acc, tiers, flags))
    for name, t in (("accuracy", acc), ("by_class", tiers), ("flagging", flags)):
        t.to_csv(ROOT / f"data/{name}{suffix}.csv", index=False)
    pd.set_option("display.width", 250)
    print(acc.to_string(index=False))
    print(tiers.to_string(index=False))
    print(flags.T.to_string())
    e = pd.read_csv(ROOT / "data/pos_duplicate_effect.csv").set_index("scan")
    p = d[d["mode"] == "pos"]
    print("pos evaluated features whose label changes without duplicates:",
          int((e.loc[p.scan, "label_deduplicated"].to_numpy() != p.label.to_numpy()).sum()), "of", len(p),
          "; selected structure changes:",
          int((e.loc[p.scan, "key_deduplicated"].to_numpy() != e.loc[p.scan, "key_current"].to_numpy()).sum()))
    wr = d[~d.app_formula]
    print(wr.groupby(["mode", "label"]).size().to_string())
    print(wr.groupby(["mode", "app_adduct"]).size().to_string())
    print("all evaluated pos by app adduct:", p.app_adduct.value_counts().to_dict())


main()

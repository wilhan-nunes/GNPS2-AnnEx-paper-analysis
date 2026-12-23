"""Step 2: compare the saved app scores with truth, following RULES.md."""
import csv, json, math, re
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Descriptors import ExactMolWt
from scipy.stats import binomtest, rankdata
RDLogger.DisableLog("rdApp.*")
GT = "../../../MSMLS_lib/data/ground_truth/"
big = rdMolStandardize.LargestFragmentChooser(); unch = rdMolStandardize.Uncharger()

def mol_of(smiles="", inchi=""):
    m = Chem.MolFromSmiles(str(smiles).split()[0]) if str(smiles).strip() not in ("", "nan") else None
    if m is None and str(inchi).startswith("InChI"): m = Chem.MolFromInchi(str(inchi))
    return m
def planar(smiles="", inchi="", inchikey=""):
    m = mol_of(smiles, inchi)
    if m is not None:
        m = unch.uncharge(big.choose(m)); Chem.RemoveStereochemistry(m)
        k = Chem.MolToInchiKey(m)
        if k: return k.split("-")[0]
    return str(inchikey).split("-")[0] or None
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())

pm = pd.read_excel(GT + "2025-01-15_msmls-platemap-lot-230-13_EB.xlsx")
pm.columns = [c.strip() for c in pm.columns]
pm["key"] = [planar(s) for s in pm.SMILES]
by_name = {norm(n): r for n, r in zip(pm.PRIMARY_NAME, pm.to_dict("records"))}
by_well = {(int(r["PLATE"]), f'{r["NROW"]}{int(r["NCOL"])}'): r for r in pm.to_dict("records")}
by_id = {int(r["ID"]): r for r in pm.to_dict("records")}

def feature_table(mode):
    d = pd.read_csv(f"inputs/{mode}_aligned_features.csv", low_memory=False)
    d.columns = [c.replace(".mzML Peak area", "") for c in d.columns]
    return d
def ms2_ids(mode):
    d = pd.read_csv(f"inputs/{mode}_aligned_features.csv", usecols=["row ID", "has_ms2"])
    return set(d["row ID"][d.has_ms2.astype(str) == "True"].astype(str))

def spectrum_source(mode):
    """File each feature's searched MS/MS spectrum was taken from (MGF SOURCE_FILE)."""
    src = {}
    for b in open(f"inputs/{mode}_aligned_features_filled.mgf").read().split("BEGIN IONS"):
        f, s = re.search(r"^FEATURE_ID=(\d+)", b, re.M), re.search(r"^SOURCE_FILE=(.+?)\.mzML", b, re.M)
        if f and s: src[f.group(1)] = s.group(1).lower()
    return src

# ---------- truth units ----------
def positive_units():
    d, out, unmatched = feature_table("pos"), [], []
    mz = d["row m/z"].values
    for r in csv.DictReader(open("inputs/pos_metadata_positive.tsv"), delimiter="\t"):
        std = by_name.get(norm(r["ATTRIBUTE_compound"]))
        if std is None and not r["ATTRIBUTE_compound"].endswith("_02"):   # spelling differs from platemap: use the well
            std = by_well[(int(r["ATTRIBUTE_plate"]), r["ATTRIBUTE_well"])]
        col = r["filename"].replace(".mzML", "")
        if std is None or col not in d: unmatched.append(r["filename"]); continue
        m = big.choose(mol_of(std["SMILES"]))
        charge = Chem.GetFormalCharge(m)
        M = ExactMolWt(unch.uncharge(m))
        p = 1.007276
        targets = [M+p, M+22.989218, M+38.963158, M+18.033823, M+p-18.010565, 2*M+p]
        if charge == 1: targets.append(ExactMolWt(m) - 0.000549)
        near = np.zeros(len(d), bool)
        for t in targets: near |= np.abs(mz - t) / t * 1e6 <= 10
        area = pd.to_numeric(d[col], errors="coerce").fillna(0).values * near
        fid = str(int(d["row ID"].values[area.argmax()])) if area.max() > 0 else None
        out.append(dict(id=int(std["ID"]), name=std["PRIMARY_NAME"], key=std["key"], feature=fid, file=col, group="main"))
    print("positive files:", len(out), "| not matched to platemap/table:", unmatched)
    return out

def negative_units():
    t = pd.read_excel(GT + "results_neg_vfinal_no_plate2H.xlsx")
    t = t[t.confidence.str[0].isin(["A", "B"])]
    d = feature_table("neg"); cols = {c.lower(): c for c in d.columns}
    out = []
    for _, r in t.iterrows():
        col = cols["neg_mix" + r["samples"].replace(". ", "_", 1).lower()]
        hit = d[(np.abs(d["row m/z"] - r.mz_obs) / r.mz_obs * 1e6 <= 10) & (np.abs(d["row retention time"] - r.rt) <= 0.1)]
        hit = hit[pd.to_numeric(hit[col], errors="coerce").fillna(0) > 0]
        fid = str(int(hit.loc[hit[col].astype(float).idxmax(), "row ID"])) if len(hit) else None
        libonly = r.confidence[0] == "A" and str(r.annotation).startswith("yes") and r.n_coeluting_adducts < 2
        out.append(dict(id=int(r.compound_id), name=r["name"], key=by_id[int(r.compound_id)]["key"], feature=fid,
                        file=col, group="library-only A" if libonly else "main"))
    print("negative A/B standards:", len(out), "| library-only A:", sum(u["group"] != "main" for u in out))
    return out

# ---------- join ----------
def join(units, mode, libs):
    sc = {str(r["scan"]): r for r in json.load(open(f"scores_{mode}_{libs}.json"))}
    ms2 = ms2_ids(mode)
    src = spectrum_source(mode)
    # Amendment 2026-12-22: a standard is scored only on a spectrum from its own file or pool,
    # and not when two different structures from that file or pool claim the same spectrum.
    claims = {}
    for u in units:
        if u["feature"] is not None and src.get(u["feature"]) == u["file"].lower():
            claims.setdefault(u["feature"], set()).add(u["key"])
    seen = set()
    for r in csv.DictReader(open(f"inputs/{mode}_merged_feature_library_search_results.tsv"), delimiter="\t"):
        if libs == "nomsmls" and "msmls" in r["library_filename"].lower(): continue
        seen.add((r["SMILES"], r["INCHI"]))
    in_hits = {planar(s, i) for s, i in seen}
    rows = []
    for u in units:
        r = dict(u, mode=mode, libs=libs, in_hits=u["key"] in in_hits)
        f = u["feature"]
        r["status"] = "no feature" if f is None else "scored" if f in sc else "no MS2" if f not in ms2 else "no library hit"
        if r["status"] == "scored" and src.get(f) != u["file"].lower(): r["status"] = "spectrum from another file"
        if r["status"] == "scored" and len(claims[f]) > 1: r["status"] = "spectrum shared by two structures"
        if r["status"] == "scored":
            s = sc[f]
            a, c = s["app_hit"], s["cos_hit"]
            r.update(label=s["confidence_label"], score=s["confidence_score"], cosine=s["max_cosine"] if c is None else c["cosine"],
                     app_name=s["top_compound"], cos_name=c["name"],
                     app_ok=a is not None and planar(a["smiles"], a["inchi"], a["inchikey"]) == u["key"],
                     cos_ok=planar(c["smiles"], c["inchi"], c["inchikey"]) == u["key"])
        rows.append(r)
    return rows

# ---------- statistics ----------
def wilson(k, n, z=1.959964):
    if not n: return "-"
    p = k / n; d = 1 + z*z/n
    c = (p + z*z/(2*n)) / d; h = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return f"{k}/{n} = {100*p:.1f}% [{100*(c-h):.1f}-{100*(c+h):.1f}]"
def auc(score, ok):
    score, ok = np.array(score, float), np.array(ok, bool)
    n1, n0 = ok.sum(), (~ok).sum()
    return round(float((rankdata(score)[ok].sum() - n1*(n1+1)/2) / (n1*n0)), 3) if n1 and n0 else None
def summarise(rows):
    out = dict(standards=len(rows), status=pd.Series([r["status"] for r in rows]).value_counts().to_dict())
    for tag, s in (("as approved: structure absent from all hits not counted", [r for r in rows if r["status"] == "scored" and r["in_hits"]]),
                   ("strict: every scored standard counted", [r for r in rows if r["status"] == "scored"])):
        o = {"app_correct": wilson(sum(r["app_ok"] for r in s), len(s)),
             "cosine_correct": wilson(sum(r["cos_ok"] for r in s), len(s))}
        for lab in ["Consistent evidence", "Inconclusive", "Inconsistent evidence", "Structure unknown"]:
            g = [r for r in s if r["label"] == lab]
            o[lab] = wilson(sum(r["app_ok"] for r in g), len(g))
        b = sum(r["app_ok"] and not r["cos_ok"] for r in s); c = sum(r["cos_ok"] and not r["app_ok"] for r in s)
        o["app_only_right"], o["cosine_only_right"] = b, c
        o["mcnemar_p"] = float(f"{binomtest(b, b+c).pvalue:.3g}") if b + c else None
        o["auc_app_score"] = auc([r["score"] for r in s], [r["app_ok"] for r in s])
        o["auc_cosine"] = auc([r["cosine"] for r in s], [r["cos_ok"] for r in s])
        out[tag] = o
    return out

units = {"pos": positive_units(), "neg": negative_units()}
results, allrows = {}, []
for mode in ("pos", "neg"):
    for libs in ("all", "nomsmls"):
        rows = join(units[mode], mode, libs); allrows += rows
        results[f"{mode} {libs}"] = summarise([r for r in rows if r["group"] == "main"])
        if any(r["group"] != "main" for r in rows):
            results[f"{mode} {libs} library-only A"] = summarise([r for r in rows if r["group"] != "main"])
pd.DataFrame(allrows).to_csv("per_standard_results.csv", index=False)
json.dump(results, open("summary.json", "w"), indent=1)
print(json.dumps(results, indent=1))

# ---------- rule 10: only the standards shared with the old 185-standard benchmark ----------
old = pd.read_csv(GT + "MSMLS_Standards.tsv", sep="\t")
old_ids = {int(by_name[norm(n)]["ID"]) for n in old.PRIMARY_NAME if norm(n) in by_name}
shared = {m: summarise([r for r in allrows if r["mode"] == m and r["libs"] == "all" and r["group"] == "main" and r["id"] in old_ids])
          for m in ("pos", "neg")}
json.dump(dict(old_standards_mapped=len(old_ids), **shared), open("summary_shared_with_old_benchmark.json", "w"), indent=1)

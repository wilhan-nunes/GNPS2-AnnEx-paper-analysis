"""Baseline comparison and failure decomposition, as set out in protocol.md.

Run from this folder: python -I -B analyze.py
"""
import pickle
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ms_entropy import calculate_entropy_similarity
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "perturbation_pilot"
OUT = HERE / "results"
sys.path.insert(0, str(PILOT))
from common import LIBS, read_mgf, structure

N_BOOT, SEED = 2000, 20261130
METHODS = ["checker", "cosine", "cosine_peaks", "entropy", "gap", "agree10", "agree3", "agree5"]
STRESS = ["jitter_30", "dropout_25", "dropout_50", "precursor_7ppm", "precursor_20ppm", "chimera_75_25",
          "chimera_50_50", "decoy"]
WEIGHT = {"support_fraction": .40, "tanimoto_score": .15, "cosine_consistency": .20, "max_cosine": .15,
          "shared_peaks_score": .05, "library_diversity_score": .05}
read = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False)

queries = read(PILOT / "results/queries.tsv").set_index("query")
cases = read(PILOT / "results/cases.tsv")[["variant", "scan", "query", "arm", "group"]]
scores = read(OUT / "scores_components.tsv")
hits = pd.read_csv(PILOT / "data/hits_top10.tsv.gz", sep="\t", keep_default_na=False, dtype={"spectrum_id": str})
raw = pd.read_csv(PILOT / "data/variant_hits.tsv", sep="\t", dtype={"spectrum_id": str})
raw["library"] = raw.library_file.str.replace(".mgf", "", regex=False)
meta = pd.read_csv(PILOT / "data/target_meta.tsv.gz", sep="\t", keep_default_na=False, low_memory=False,
                   dtype={"spectrum_id": str}).drop_duplicates(["library", "spectrum_id"])
unchanged_all = raw[raw.query_scan % 100 == 0].merge(meta, on=["library", "spectrum_id"])

# ---- spectra ----------------------------------------------------------------
query_peaks = {int(h["SCANS"]): p for h, p in read_mgf(PILOT / "data/variants.mgf")}
need = {}
for d in (hits, unchanged_all):
    for lib, sid in zip(d.library, d.spectrum_id):
        need.setdefault(lib, set()).add(sid)
lib_peaks = {}
for lib, ids in need.items():
    for head, peaks in read_mgf(LIBS / f"{lib}.mgf"):
        if head.get("SPECTRUMID") in ids:
            lib_peaks[(lib, head["SPECTRUMID"])] = peaks
_cache = {}


def entropy_sim(scan, lib, sid, precursor):
    k = (scan, lib, sid)
    if k not in _cache:
        def prep(p):
            a = np.array([x for x in p if x[0] <= precursor - 1.6 and x[1] > 0], dtype=np.float32)
            return a[np.argsort(a[:, 0])] if len(a) else None
        a, b = prep(query_peaks[scan]), prep(lib_peaks[(lib, sid)])
        _cache[k] = 0.0 if a is None or b is None else float(calculate_entropy_similarity(
            a, b, ms2_tolerance_in_da=0.02, clean_spectra=True, noise_threshold=0.01))
    return _cache[k]


# ---- one record per case ----------------------------------------------------
rows = []
hit_groups = {k: g for k, g in hits.groupby(["variant", "scan"], sort=False)}
for c in cases.merge(scores, on=["variant", "scan"], how="left").to_dict("records"):
    q = queries.loc[c["query"]]
    truth = "" if c["variant"] in ("decoy", "correct_removed") else q.key
    g = hit_groups.get((c["variant"], c["scan"]))
    rec = dict(c, truth=truth, hit=g is not None)
    if g is None:
        rows.append(rec)
        continue
    g = g.copy()
    g["entropy"] = [entropy_sim(c["scan"], l, s, p) for l, s, p in zip(g.library, g.spectrum_id, g.precursor_mz)]
    annot = c["structure_key"]
    if annot not in set(g.key):
        s = structure(c["winner_smiles"])
        annot = s[0] if s else ""
    top = g.iloc[0]
    ent = g.loc[g.entropy.idxmax()]
    annotations = {"checker": annot, "top": top.key, "entropy": ent.key}
    for who, key in annotations.items():
        rec[f"key_{who}"] = key
        rec[f"status_{who}"] = "unassessed" if not key else "correct" if key == truth else "wrong"
        if not key:
            continue
        mine, other = g[g.key == key], g[(g.key != "") & (g.key != key)]
        assert len(mine), (c["variant"], c["scan"], who)
        best = mine.loc[mine.cosine.idxmax()]
        f = {"checker": 100 - float(c["score"]), "cosine": 1 - best.cosine,
             "cosine_peaks": 1 - best.cosine * min(best.matched_peaks, 6) / 6,
             "entropy": 1 - mine.entropy.max(),
             "gap": -(best.cosine - other.cosine.max()) if len(other) else -1.0}
        structured = g[g.key != ""]
        for n in (3, 5, 10):
            f[f"agree{n}"] = 1 - float((structured.head(n).key == key).mean())
        rec.update({f"{who}__{m}": v for m, v in f.items()})
        rec[f"{who}__libraries"] = mine.library.nunique()
        rec[f"{who}__spectra"] = len(mine)
    rows.append(rec)
d = pd.DataFrame(rows)
d["libraries"] = d["checker__libraries"]
d["n_fragments"] = d["query"].map(queries.n_fragments)
d.to_csv(OUT / "cases.tsv", sep="\t", index=False)
SETS = {"P3": d.variant.isin(["unchanged", "correct_removed"]), "P1": d.variant == "unchanged",
        "stress": d.variant.isin(STRESS)}


# ---- metrics ------------------------------------------------------------------
def roc(score, wrong):
    order = np.argsort(-score, kind="stable")
    s, w = score[order], wrong[order]
    last = np.r_[s[1:] != s[:-1], True]
    tpr = np.r_[0, np.cumsum(w)[last] / w.sum()]
    fpr = np.r_[0, np.cumsum(~w)[last] / (~w).sum()]
    return fpr, tpr


def auc_tpr(score, wrong, levels):
    fpr, tpr = roc(score, wrong)
    return [np.trapz(tpr, fpr)] + [float(np.interp(x, fpr, tpr)) for x in levels]


def evaluate(t, design, who):
    """design 'B:<annotation>' shares one annotation; 'A' lets each system annotate."""
    def pick(m):
        a = who if design == "B" else {"checker": "checker", "entropy": "entropy"}.get(m, "top")
        x = t[t[f"status_{a}"].isin(["correct", "wrong"])]
        return x["query"].to_numpy(), x[f"{a}__{m}"].to_numpy(float), (x[f"status_{a}"] == "wrong").to_numpy(), x
    q0, _, w0, x0 = pick("checker")
    own = float((x0.label[~w0] != "Consistent evidence").mean())
    levels = [0.10, 0.20, own]
    data = {m: pick(m)[:3] for m in METHODS}
    compounds = np.unique(np.concatenate([v[0] for v in data.values()]))
    index = {m: {c: np.flatnonzero(v[0] == c) for c in compounds} for m, v in data.items()}
    rng = np.random.default_rng(SEED)
    boot = {m: [] for m in METHODS}
    while len(boot["checker"]) < N_BOOT:
        draw = rng.choice(compounds, len(compounds))
        idx = {m: np.concatenate([index[m][c] for c in draw]) for m in METHODS}
        if any(v[2][idx[m]].all() or not v[2][idx[m]].any() for m, v in data.items()):
            continue
        for m, (_, s, w) in data.items():
            boot[m].append(auc_tpr(s[idx[m]], w[idx[m]], levels))
    out = []
    for m, (_, s, w) in data.items():
        point, b = auc_tpr(s, w, levels), np.array(boot[m])
        diff = np.array(boot["checker"]) - b
        row = dict(method=m, wrong=int(w.sum()), correct=int((~w).sum()), checker_own_rate=round(own, 3))
        for i, name in enumerate(["auc", "flag_at_10", "flag_at_20", "flag_at_own"]):
            row[name] = round(point[i], 3)
            row[name + "_lo"], row[name + "_hi"] = np.percentile(b[:, i], [2.5, 97.5]).round(3)
        lo, hi = np.percentile(diff[:, 0], [2.5, 97.5])
        row.update(auc_diff_checker_minus=round(point and auc_tpr(*data["checker"][1:], levels)[0] - point[0], 3),
                   diff_lo=round(lo, 3), diff_hi=round(hi, 3),
                   reading="" if m == "checker" else "checker better" if lo > 0 else "checker worse" if hi < 0
                   else "not distinguished")
        out.append(row)
    return pd.DataFrame(out)


tables = []
for name in ("P3", "P1", "stress"):
    t = d[SETS[name] & d.hit]
    for design, who in (("B", "checker"), ("B", "top"), ("A", "checker")):
        r = evaluate(t, design, who)
        r.insert(0, "annotation", who if design == "B" else "own")
        r.insert(0, "design", design)
        r.insert(0, "set", name)
        tables.append(r)
# added after seeing results (not in the protocol): primary set without the lipid arm
r = evaluate(d[SETS["P3"] & d.hit & (d.arm == "main")], "B", "checker")
r.insert(0, "annotation", "checker")
r.insert(0, "design", "B")
r.insert(0, "set", "P3_main_posthoc")
tables.append(r)
res = pd.concat(tables)
res.to_csv(OUT / "baseline_metrics.tsv", sep="\t", index=False)

counts = []
for name, sel in SETS.items():
    t = d[sel]
    for who in ("checker", "top", "entropy"):
        s = t[f"status_{who}"].where(t.hit, "no hit")
        counts.append(dict(set=name, annotator=who, cases=len(t), **s.value_counts().to_dict()))
pd.DataFrame(counts).fillna(0).to_csv(OUT / "case_counts.tsv", sep="\t", index=False)

# calibration with compound bootstrap
rng = np.random.default_rng(SEED)
cal = []
for name in ("P1", "P3"):
    t = d[SETS[name] & d.status_checker.isin(["correct", "wrong"])]
    for lab, g in t.groupby("label"):
        per = g.groupby("query").status_checker.agg(lambda s: ((s == "correct").sum(), len(s)))
        a = np.array(list(per))
        b = a[rng.integers(0, len(a), (N_BOOT, len(a)))].sum(axis=1)
        lo, hi = np.percentile(b[:, 0] / b[:, 1], [2.5, 97.5])
        cal.append(dict(set=name, evidence_class=lab, cases=len(g), correct=int((g.status_checker == "correct").sum()),
                        share_correct=round(a[:, 0].sum() / a[:, 1].sum(), 3), lo=round(lo, 3), hi=round(hi, 3)))
pd.DataFrame(cal).to_csv(OUT / "calibration.tsv", sep="\t", index=False)

# subgroups, design B with the checker annotation
t = d[SETS["P3"] & d.status_checker.isin(["correct", "wrong"])].copy()
t["fragments"] = np.where(t.n_fragments <= 6, "<=6", ">6")
t["support_libraries"] = t.libraries.map(lambda x: "3+" if x >= 3 else str(int(x)))
sub = []
for col in ("arm", "fragments", "group", "support_libraries"):
    for value, g in t.groupby(col):
        w = (g.status_checker == "wrong").to_numpy()
        row = dict(subgroup=col, value=value, wrong=int(w.sum()), correct=int((~w).sum()),
                   wrong_consistent=int((w & (g.label == "Consistent evidence")).sum()),
                   correct_not_consistent=int((~w & (g.label != "Consistent evidence")).sum()))
        if min(w.sum(), (~w).sum()) >= 5:
            for m in ("checker", "cosine", "entropy", "gap", "agree10"):
                row["auc_" + m] = round(auc_tpr(g[f"checker__{m}"].to_numpy(float), w, [])[0], 3)
        sub.append(row)
pd.DataFrame(sub).to_csv(OUT / "subgroups.tsv", sep="\t", index=False)

# ---- ROC figure -----------------------------------------------------------------
LABEL = {"checker": "Checker", "cosine": "Cosine", "cosine_peaks": "Cosine + peaks", "entropy": "Entropy similarity",
         "gap": "Top-two gap", "agree10": "Top-10 agreement"}
STYLE = {"checker": ("black", "-", 2.0), "cosine": ("#1f5f99", "-", 1), "cosine_peaks": ("#1f5f99", "--", 1),
         "entropy": ("#b2493f", "-", 1), "gap": ("#b2493f", "--", 1), "agree10": ("#777777", ":", 1.4)}
mpl.rcParams.update({"font.size": 7, "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"],
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.6), sharex=True, sharey=True)
panels = [("P3", "checker", "(a) Primary set, checker annotation"), ("P3", "top", "(b) Primary set, top-hit annotation"),
          ("P1", "checker", "(c) Unchanged spectra only")]
for ax, (name, who, title) in zip(axes, panels):
    x = d[SETS[name] & d[f"status_{who}"].isin(["correct", "wrong"])]
    w = (x[f"status_{who}"] == "wrong").to_numpy()
    for m, lab in LABEL.items():
        c, ls, lw = STYLE[m]
        ax.plot(*roc(x[f"{who}__{m}"].to_numpy(float), w), color=c, ls=ls, lw=lw, label=lab)
    ax.plot([0, 1], [0, 1], color="#cccccc", lw=0.6, zorder=0)
    ax.set_title(f"{title}\n{w.sum()} wrong, {(~w).sum()} correct", fontsize=6.5)
    ax.set_aspect("equal")
    ax.set_xlabel("Correct answers flagged")
axes[0].set_ylabel("Wrong answers flagged")
fig.legend(*axes[0].get_legend_handles_labels(), ncol=6, frameon=False, loc="lower center", fontsize=6.3)
fig.tight_layout(rect=(0, 0.09, 1, 1))
fig.savefig(OUT / "roc_curves.svg")
fig.savefig(OUT / "roc_curves.png", dpi=300)
plt.close(fig)

# ---- failure decomposition ---------------------------------------------------------
def scaffold(smiles):
    m = Chem.MolFromSmiles(smiles)
    return MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) if m else ""


fails = d[SETS["P3"] & (d.status_checker == "wrong")].copy()
cat, plots = [], []
for r in fails.sort_values(["label", "score"], ascending=[True, False]).to_dict("records"):
    q = queries.loc[r["query"]]
    g = hit_groups[(r["variant"], r["scan"])]
    mine = g[g.key == r["key_checker"]]
    best = mine.loc[mine.cosine.idxmax()]
    a, t_ = structure(best.smiles), structure(q.smiles)
    if a is None:
        a = structure(r["winner_smiles"])
    smi = best.smiles or r["winner_smiles"]
    if a[1] != t_[1]:
        kind = "different formula"
    elif scaffold(smi) and scaffold(smi) == scaffold(q.smiles):
        kind = "isomer, same ring scaffold"
    elif not scaffold(smi) and not scaffold(q.smiles):
        kind = "isomer, acyclic"
    else:
        kind = "isomer, different scaffold"
    uscan = r["query"] * 100
    pool = unchanged_all[unchanged_all.query_scan == uscan]
    truth_hits = pool[pool.key == q.key]
    sim_wrong = max(entropy_sim(uscan, l, s, q.precursor_mz) for l, s in zip(mine.library, mine.spectrum_id))
    sim_truth, cos_truth, tbest = np.nan, np.nan, None
    if len(truth_hits):
        sims = [entropy_sim(uscan, l, s, q.precursor_mz) for l, s in zip(truth_hits.library, truth_hits.spectrum_id)]
        sim_truth, cos_truth = max(sims), truth_hits.cosine.max()
        tbest = truth_hits.iloc[int(np.argmax(sims))]
    if tbest is None:
        evidence = "correct structure not retrieved"
    elif abs(sim_truth - sim_wrong) <= 0.05:
        evidence = "correct and wrong spectra about equally similar"
    elif sim_truth > sim_wrong:
        evidence = "correct spectrum clearly more similar"
    else:
        evidence = "wrong spectrum more similar"
    row = dict(query=r["query"], variant=r["variant"], arm=r["arm"], truth_name=q["name"], app_name=r["top_compound"],
               label=r["label"], score=r["score"], kind=kind, evidence=evidence, truth_hits_all=len(truth_hits),
               wrong_support=f'{r["supporting"]}/{r["total"]}', support_libraries=mine.library.nunique(),
               best_cosine_wrong=round(mine.cosine.max(), 3), best_cosine_truth=round(cos_truth, 3),
               entropy_wrong=round(sim_wrong, 3), entropy_truth=round(sim_truth, 3),
               mz_factor=r["mz_precision"], tanimoto_source=r["tanimoto_source"])
    row.update({f"points_{k}": round(100 * w * float(r[k]), 1) for k, w in WEIGHT.items()})
    cat.append(row)
    plots.append((row, q, uscan, best, tbest))
cat = pd.DataFrame(cat)
cat.to_csv(OUT / "failures.tsv", sep="\t", index=False)
ok = d[SETS["P1"] & (d.status_checker == "correct") & (d.label == "Consistent evidence")]
comp = pd.DataFrame({
    "correct_consistent": [100 * w * ok[k].astype(float).mean() for k, w in WEIGHT.items()],
    "wrong_consistent": [cat.loc[cat.label == "Consistent evidence", f"points_{k}"].mean() for k in WEIGHT],
    "wrong_other": [cat.loc[cat.label != "Consistent evidence", f"points_{k}"].mean() for k in WEIGHT],
    "maximum": [100 * w for w in WEIGHT.values()]}, index=list(WEIGHT)).round(1)
comp.loc["cases"] = [len(ok), int((cat.label == "Consistent evidence").sum()),
                     int((cat.label != "Consistent evidence").sum()), np.nan]
comp.to_csv(OUT / "component_points.tsv", sep="\t")


# ---- mirror plots: wrong-but-consistent first, one row per query and wrong structure ---
def mirror(ax, qp, lp, precursor, title):
    for peaks, sign in ((qp, 1), (lp, -1)):
        a = np.array(peaks, float)
        a = a[a[:, 0] <= precursor + 2]
        a[:, 1] /= a[:, 1].max()
        other = np.array(lp if sign == 1 else qp, float)[:, 0]
        match = np.array([np.min(np.abs(other - m)) <= 0.02 for m in a[:, 0]])
        for sel, color in ((match, "#1f5f99"), (~match, "#999999")):
            ax.vlines(a[sel, 0], 0, sign * a[sel, 1], color=color, lw=0.8)
    ax.axhline(0, color="black", lw=0.5)
    ax.set_ylim(-1.08, 1.08)
    ax.set_xlim(40, precursor + 8)
    ax.set_yticks([-1, 0, 1], ["1", "0", "1"])
    ax.set_title(title, fontsize=6.2)


seen, chosen = set(), []
for p in plots:
    k = (p[0]["query"], p[3].key)
    if k not in seen:
        seen.add(k)
        chosen.append(p)
chosen.sort(key=lambda p: (p[0]["label"] != "Consistent evidence", -p[0]["score"]))
for page in range(0, len(chosen), 5):
    part = chosen[page:page + 5]
    fig, axes = plt.subplots(len(part), 2, figsize=(7.0, 1.75 * len(part)), squeeze=False)
    for i, (row, q, uscan, wrong, right) in enumerate(part):
        qp = query_peaks[uscan]
        name = lambda s: str(s)[:38]
        mirror(axes[i, 0], qp, lib_peaks[(wrong.library, wrong.spectrum_id)], q.precursor_mz,
               f'q{row["query"]} {name(q["name"])}\nvs chosen: {name(wrong["name"])} ({row["label"]}, {row["score"]})')
        if right is None:
            axes[i, 1].axis("off")
            axes[i, 1].text(0.5, 0.5, "correct structure not retrieved", ha="center", transform=axes[i, 1].transAxes)
        else:
            mirror(axes[i, 1], qp, lib_peaks[(right.library, right.spectrum_id)], q.precursor_mz,
                   f'q{row["query"]} query vs correct structure\n{name(right["name"])} ({right.library})')
    for ax in axes[-1]:
        ax.set_xlabel("m/z")
    fig.tight_layout()
    fig.savefig(HERE / f"mirror_plots/failures_page{page // 5 + 1}.png", dpi=220)
    plt.close(fig)

pd.set_option("display.width", 250)
print(pd.DataFrame(counts).fillna(0).to_string(index=False))
cols = ["set", "design", "annotation", "method", "wrong", "correct", "auc", "auc_lo", "auc_hi", "flag_at_10",
        "flag_at_20", "flag_at_own", "auc_diff_checker_minus", "diff_lo", "diff_hi", "reading"]
print(res[cols].to_string(index=False))
print(pd.DataFrame(cal).to_string(index=False))
print(pd.DataFrame(sub).to_string(index=False))
print(comp.to_string())
print(cat.groupby([cat.label, "kind"]).size().to_string())
print(cat.groupby([cat.label, "evidence"]).size().to_string())
print(cat[cat.label == "Consistent evidence"][["query", "variant", "kind", "evidence", "wrong_support",
      "support_libraries", "best_cosine_wrong", "best_cosine_truth", "entropy_wrong", "entropy_truth", "score"]].to_string(index=False))
print("mirror pages:", (len(chosen) + 4) // 5, "cases:", len(chosen))

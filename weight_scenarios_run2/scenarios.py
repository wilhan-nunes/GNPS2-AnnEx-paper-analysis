"""Run the scenarios and the weight search fixed in protocol.md (development data only).

Run from this folder after extract.py: python -I -B scenarios.py
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from ms_entropy import calculate_entropy_similarity

HERE = Path(__file__).resolve().parent
PILOT, RUN1, OUT = HERE.parent / "perturbation_pilot", HERE.parent / "failure_analysis_run1", HERE / "results"
sys.path.insert(0, str(PILOT))
from common import LIBS, read_mgf

N_BOOT, SEED = 2000, 20261202
STRESS = ["jitter_30", "dropout_25", "dropout_50", "precursor_7ppm", "precursor_20ppm", "chimera_75_25",
          "chimera_50_50", "decoy"]
S0W = np.array([.40, .15, .20, .15, .05, .05, 0])  # structure, Tanimoto, consistency, max cosine, shared, libs, sep
WEIGHTS = {"S0": S0W,
           "A1": [.25, .15, .20, .30, .05, .05, 0], "A2": [.20, .15, .10, .45, .05, .05, 0],
           "A3": [.40, .15, 0, .35, .05, .05, 0], "A4": [.20, .08, .20, .42, .05, .05, 0],
           "A5": [.30, .15, .10, .25, .15, .05, 0]}
B1W = [.20, .15, .20, .15, .05, .05, .20]
read = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False, dtype={"spectrum_id": str})

cases = pd.read_csv(RUN1 / "results/cases.tsv", sep="\t")
cases = cases[cases.hit].reset_index(drop=True)
hits = read(OUT / "hit_groups.tsv")
wcrs = pd.read_csv(OUT / "group_wcrs.tsv", sep="\t")
app = pd.read_csv(OUT / "app_scores.tsv", sep="\t")
queries = read(PILOT / "results/queries.tsv").set_index("query")
compounds = read(RUN1 / "development_compounds.tsv").set_index("query")

# ---- entropy similarity per hit (same settings as run 1) ---------------------
query_peaks = {int(h["SCANS"]): p for h, p in read_mgf(PILOT / "data/variants.mgf")}
need = {}
for lib, sid in zip(hits.library, hits.spectrum_id):
    need.setdefault(lib, set()).add(sid)
lib_peaks = {(lib, h["SPECTRUMID"]): p for lib, ids in need.items()
             for h, p in read_mgf(LIBS / f"{lib}.mgf") if h.get("SPECTRUMID") in ids}


def entropy_sim(r):
    def prep(p):
        a = np.array([x for x in p if x[0] <= r.precursor_mz - 1.6 and x[1] > 0], dtype=np.float32)
        return a[np.argsort(a[:, 0])] if len(a) else None
    a, b = prep(query_peaks[r.scan]), prep(lib_peaks[(r.library, r.spectrum_id)])
    return 0.0 if a is None or b is None else float(calculate_entropy_similarity(
        a, b, ms2_tolerance_in_da=0.02, clean_spectra=True, noise_threshold=0.01))


hits["entropy"] = [entropy_sim(r) for r in hits.itertuples()]
H = {k: g for k, g in hits.groupby(["variant", "scan"], sort=False)}
W = wcrs.set_index(["variant", "scan", "group"])
A = app.set_index(["variant", "scan"])


def components(variant, scan, group):
    """The app's six components and m/z factor for one support group."""
    g = H[(variant, scan)]
    s = g[g.group == group]
    info, a = W.loc[(variant, scan, group)], A.loc[(variant, scan)]
    n, total = len(s), len(g)
    if group == a.support_group:
        tan = a.tanimoto
    else:
        assert pd.notna(info.wcrs_similarity)
        tan = info.wcrs_similarity
    cons = 0.0 if n < 2 else max(0.0, 1 - min(1.0, s.cosine.std() / s.cosine.mean()))
    mp, q = s.matched_peaks.mean(), info.query_peaks
    shared = min(1.0, mp / q) if pd.notna(q) and q > 0 else mp / (mp + 5)
    libs = s.library_file[~s.library_file.str.lower().isin(["nan", "", "none"])].nunique()
    f = [(n + 1) / (total + 2), tan, cons, s.cosine.max(), shared, min(libs, 5) / 5]
    mz = 1.0 if np.median(s.ppm.astype(float)) <= 5 else 0.7
    return np.array(f, float), mz, bool((g.smiles_used == "").all())


def finish(raw, unknown):
    return round(min(raw * 0.5, 55.0) if unknown else min(100.0, max(0.0, raw)), 1)


def similarity(g, key, col):
    """(chosen similarity, best other structure's similarity or None, best same-formula other or None)."""
    mine = g[g.key == key]
    other = g[(g.key != "") & (g.key != key)]
    same = other[other.formula.isin(set(mine.formula))]
    return mine[col].max(), (other[col].max() if len(other) else None), (same[col].max() if len(same) else None)


def sep_of(chosen, other):
    return 1.0 if other is None else float(np.clip(0.5 + (chosen - other) / 0.2, 0, 1))


records, features, bad = [], [], []
for c in cases.to_dict("records"):
    v, scan = c["variant"], c["scan"]
    g, a = H[(v, scan)], A.loc[(v, scan)]
    f, mz, unknown = components(v, scan, a.support_group)
    base_raw = 100 * mz * float(S0W[:6] @ f)
    s0 = finish(base_raw, unknown)
    if abs(s0 - c["score"]) > 0.05 or abs(a.score - c["score"]) > 0.05:
        bad.append((v, scan, c["score"], a.score, s0))
    key = c["key_checker"] if isinstance(c["key_checker"], str) else ""
    rec = dict(variant=v, scan=scan, query=c["query"], arm=c["arm"], n_fragments=c["n_fragments"],
               libraries=c["checker__libraries"], truth=c["truth"] if isinstance(c["truth"], str) else "",
               status=c["status_checker"], cosine_flag=c["checker__cosine"], S0=s0)
    sims = {m: similarity(g, key, col) if key else None for m, col in (("c", "cosine"), ("e", "entropy"))}
    for name, w in WEIGHTS.items():
        rec[name] = finish(100 * mz * float(np.array(w)[:6] @ f), unknown) if name != "S0" else s0
    for m in "ce":
        if not key:
            rec.update({f"{b}{m}": s0 for b in ("B1", "B2", "B3", "B4")})
            continue
        chosen, other, same = sims[m]
        sep = sep_of(chosen, other)
        deficit = 0.0 if other is None else max(0.0, other - chosen)
        rec[f"B1{m}"] = finish(100 * mz * float(np.array(B1W) @ np.r_[f, sep]), unknown)
        rec[f"B2{m}"] = finish(base_raw * (1 - 0.3 * min(1.0, deficit / 0.1)), unknown)
        rec[f"B3{m}"] = min(s0, 79.9) if deficit > 0.05 else s0
        rec[f"B4{m}"] = min(s0, 79.9) if same is not None and same >= chosen - 0.05 else s0
    rec["B5"] = min(s0, 79.9) if key and c["checker__libraries"] < 2 else s0
    for m, col in (("c", "cosine"), ("e", "entropy")):
        structured = g[g.key != ""]
        if len(structured):
            top = structured.loc[structured[col].idxmax()]
            bf, bmz, bunk = components(v, scan, top.group)
            rec[f"B6{m}"] = finish(100 * bmz * float(S0W[:6] @ bf), bunk)
            akey = key if (top.group == a.support_group and m == "c" and key) else top.key
        else:
            rec[f"B6{m}"], akey = s0, key
        rec[f"B6{m}_status"] = "unassessed" if not akey else "correct" if akey == rec["truth"] else "wrong"
        rec[f"B6{m}_changed"] = akey != key
    records.append(rec)
    features.append(np.r_[f, sep_of(*sims["c"][:2]) if key else 0.0] * 100 * mz)
if bad:
    print(bad[:10])
    raise SystemExit(f"STOP: S0 not reproduced in {len(bad)} cases")
d = pd.DataFrame(records)
F = np.array(features)
print(f"S0 reproduces the app in all {len(d)} cases")
d.to_csv(OUT / "case_scores.tsv", sep="\t", index=False)
SCEN = ["S0", "A1", "A2", "A3", "A4", "A5"] + [f"B{i}{m}" for i in (1, 2, 3, 4) for m in "ce"] + ["B5", "B6c", "B6e"]
status_col = lambda s: f"{s}_status" if s.startswith("B6") else "status"
SETS = {"P3": d.variant.isin(["unchanged", "correct_removed"]), "P1": d.variant == "unchanged",
        "stress": d.variant.isin(STRESS)}


# ---- metrics ------------------------------------------------------------------
def roc(flag, wrong):
    order = np.argsort(-flag, kind="stable")
    s, w = flag[order], wrong[order]
    last = np.r_[s[1:] != s[:-1], True]
    return np.r_[0, np.cumsum(~w)[last] / (~w).sum()], np.r_[0, np.cumsum(w)[last] / w.sum()]


def metrics(flag, wrong):
    fpr, tpr = roc(flag, wrong)
    return np.array([np.trapz(tpr, fpr), np.interp(0.10, fpr, tpr), np.interp(0.20, fpr, tpr)])


def arrays(t, name):
    """flag score, wrong indicator and compound for one scenario (or 'cosine') on a case table."""
    st = t[status_col(name) if name != "cosine" else "status"]
    keep = st.isin(["correct", "wrong"]).to_numpy()
    flag = t.cosine_flag if name == "cosine" else 100 - t[name]
    return flag.to_numpy(float)[keep], (st == "wrong").to_numpy()[keep], t["query"].to_numpy()[keep]


def evaluate(t):
    names = SCEN + ["cosine"]
    data = {n: arrays(t, n) for n in names}
    comp = np.unique(t["query"])
    index = {n: {c: np.flatnonzero(v[2] == c) for c in comp} for n, v in data.items()}
    rng = np.random.default_rng(SEED)
    boot = {n: [] for n in names}
    while len(boot["S0"]) < N_BOOT:
        draw = rng.choice(comp, len(comp))
        idx = {n: np.concatenate([index[n][c] for c in draw]) for n in names}
        if any(v[1][idx[n]].all() or not v[1][idx[n]].any() for n, v in data.items()):
            continue
        for n, (fl, w, _) in data.items():
            boot[n].append(metrics(fl[idx[n]], w[idx[n]]))
    boot = {n: np.array(b) for n, b in boot.items()}
    point = {n: metrics(v[0], v[1]) for n, v in data.items()}
    rows = []
    for n, (fl, w, _) in data.items():
        row = dict(scenario=n, wrong=int(w.sum()), correct=int((~w).sum()))
        for i, m in enumerate(["auc", "flag10", "flag20"]):
            row[m] = round(point[n][i], 3)
            row[m + "_lo"], row[m + "_hi"] = np.percentile(boot[n][:, i], [2.5, 97.5]).round(3)
            for ref in ("S0", "cosine"):
                diff = boot[n][:, i] - boot[ref][:, i]
                row[f"{m}_vs_{ref}"] = round(point[n][i] - point[ref][i], 3)
                row[f"{m}_vs_{ref}_lo"], row[f"{m}_vs_{ref}_hi"] = np.percentile(diff, [2.5, 97.5]).round(3)
        if n != "cosine":
            cut = fl > 100 - 80  # score below 80
            cw, cc = cut[w].mean(), cut[~w].mean()
            f0 = roc(data["S0"][0], data["S0"][1])
            row.update(cut_wrong=int(cut[w].sum()), cut_correct=int(cut[~w].sum()),
                       cut_gain_vs_S0=round(cw - np.interp(cc, *f0), 3))
        rows.append(row)
    return pd.DataFrame(rows)


res = pd.concat([evaluate(d[m]).assign(set=k) for k, m in SETS.items()])
res.to_csv(OUT / "scenario_metrics.tsv", sep="\t", index=False)

# subgroups and the decision rule
t = d[SETS["P3"]].copy()
t["fragments"] = np.where(t.n_fragments <= 6, "<=6", ">6")
t["support_libraries"] = t.libraries.map(lambda x: "3+" if x >= 3 else str(int(x)) if x == x else "none")
groups = [("unchanged only", SETS["P1"][t.index])] + [(f"{c}={v}", t[c] == v) for c in
          ("arm", "fragments", "support_libraries") for v in sorted(t[c].unique())]
sub = []
for label, sel in groups:
    for n in SCEN:
        fl, w, _ = arrays(t[sel], n)
        if min(w.sum(), (~w).sum()) >= 5:
            sub.append(dict(subgroup=label, scenario=n, wrong=int(w.sum()), correct=int((~w).sum()),
                            auc=round(metrics(fl, w)[0], 3)))
sub = pd.DataFrame(sub)
base = sub[sub.scenario == "S0"].set_index("subgroup").auc
sub["change"] = (sub.auc - sub.subgroup.map(base)).round(3)
sub.to_csv(OUT / "subgroups.tsv", sep="\t", index=False)
p3 = res[res.set == "P3"].set_index("scenario")
verdict = []
for n in SCEN[1:]:
    r, s = p3.loc[n], sub[sub.scenario == n]
    worst = s.loc[s.change.idxmin()]
    more = r.flag10_vs_S0 > 0 and r.flag20_vs_S0 > 0
    cand = more and worst.change >= -0.05
    verdict.append(dict(scenario=n, more_at_10_and_20=more, worst_subgroup=worst.subgroup, worst_change=worst.change,
                        verdict="supported" if cand and r.auc_vs_S0_lo > 0 else "candidate" if cand else "fails"))
verdict = pd.DataFrame(verdict)
verdict.to_csv(OUT / "verdicts.tsv", sep="\t", index=False)

# the run 1 wrong-but-consistent cases, and correct answers moved across the cutoff
P = d[SETS["P3"]]
target = P[(P.status == "wrong") & (P.S0 >= 80)]
caught, moves = [], []
for n in SCEN[1:]:
    st = P[status_col(n)]
    fixed = target[(P.loc[target.index, status_col(n)] == "correct") | (target[n] < 80)]
    caught.append(dict(scenario=n, cases_resolved=len(fixed), of=len(target),
                       queries=",".join(map(str, sorted(fixed["query"].unique())))))
    was_ok = (P.status == "correct") & (P.S0 >= 80)
    gained = (P.status == "correct") & (P.S0 < 80)
    moves.append(dict(scenario=n, correct_consistent=int(((st == "correct") & (P[n] >= 80)).sum()),
                      correct_lost=int((was_ok & ~((st == "correct") & (P[n] >= 80))).sum()),
                      correct_gained=int((gained & (st == "correct") & (P[n] >= 80)).sum()),
                      wrong_consistent=int(((st == "wrong") & (P[n] >= 80)).sum()),
                      wrong_total=int((st == "wrong").sum()), correct_total=int((st == "correct").sum()),
                      annotation_changed=int(P[f"{n}_changed"].sum()) if n.startswith("B6") else 0))
pd.DataFrame(caught).to_csv(OUT / "resolved_failures.tsv", sep="\t", index=False)
pd.DataFrame(moves).to_csv(OUT / "class_moves.tsv", sep="\t", index=False)

# ---- weight search --------------------------------------------------------------
sel = (SETS["P3"] & d.status.isin(["correct", "wrong"])).to_numpy()
X, wrong, q = F[sel], (d.status[sel] == "wrong").to_numpy(), d["query"][sel].to_numpy()
vec = []
for bars in itertools.combinations(range(26), 6):
    vec.append(np.diff(np.r_[-1, bars, 26]) - 1)
V = np.array(vec) / 20.0
V = V[np.argsort(np.abs(V - S0W).sum(axis=1), kind="stable")]  # ties go to the vector closest to S0
S = np.round(V @ X.T, 1).astype(np.float32)
S0s = np.round(X @ S0W, 1).astype(np.float32)
LEVELS = (0.10, 0.20)


def threshold(scores, correct):
    """A case is flagged if its score is below this: at most the given share of training correct cases."""
    c = scores[..., correct]
    ks = [int(np.floor(x * correct.sum())) for x in LEVELS]
    part = np.partition(c, ks, axis=-1)
    return [part[..., k] for k in ks]


def best_vector(train):
    cor, wr = train & ~wrong, train & wrong
    obj = sum((S[:, wr] < t[:, None]).mean(axis=1) for t in threshold(S, cor)) / 2
    return int(np.argmax(obj)), float(obj.max()), obj


full_i, full_obj, all_obj = best_vector(np.ones(len(wrong), bool))
s0_i = int(np.flatnonzero(np.isclose(V, S0W).all(axis=1))[0])
group = np.array([compounds.murcko_scaffold[x] or f"query{x}" for x in q])
names = np.unique(group)
rng = np.random.default_rng(SEED)
cv, chosen_w = [], []
for rep in range(20):
    fold_of = dict(zip(rng.permutation(names), np.arange(len(names)) % 5))
    fold = np.array([fold_of[x] for x in group])
    flags = {k: np.zeros((2, len(wrong)), bool) for k in ("search", "S0")}
    pooled = {k: np.zeros(len(wrong)) for k in flags}
    for k in range(5):
        train, test = fold != k, fold == k
        i = best_vector(train)[0]
        chosen_w.append(V[i])
        for label, s in (("search", S[i]), ("S0", S0s)):
            for j, thr in enumerate(threshold(s, train & ~wrong)):
                flags[label][j, test] = s[test] < thr
            pooled[label][test] = s[test]
    for label in flags:
        row = dict(repeat=rep, weights=label, auc=metrics(100 - pooled[label], wrong)[0])
        for j, x in enumerate(LEVELS):
            row[f"wrong_flagged_{int(x*100)}"] = flags[label][j, wrong].mean()
            row[f"correct_flagged_{int(x*100)}"] = flags[label][j, ~wrong].mean()
            row[f"gain_over_S0_{int(x*100)}"] = flags[label][j, wrong].mean() - np.interp(
                flags[label][j, ~wrong].mean(), *roc((100 - S0s).astype(float), wrong))
        cv.append(row)
cv = pd.DataFrame(cv)
cv.to_csv(OUT / "weight_search_cv.tsv", sep="\t", index=False)
cols = ["structure", "tanimoto", "consistency", "max_cosine", "shared", "libraries", "separation"]
near = V[all_obj >= full_obj - 1e-9]
summary = pd.DataFrame([V[full_i], np.mean(chosen_w, axis=0), np.min(chosen_w, axis=0), np.max(chosen_w, axis=0),
                        near.mean(axis=0)], columns=cols,
                       index=["best on all data", "mean over folds", "min over folds", "max over folds",
                              f"mean of {len(near)} tied best"]).round(3)
summary.to_csv(OUT / "weight_search_weights.tsv", sep="\t")

pd.set_option("display.width", 250)
show = ["scenario", "wrong", "correct", "auc", "auc_lo", "auc_hi", "flag10", "flag20", "auc_vs_S0", "auc_vs_S0_lo",
        "auc_vs_S0_hi", "flag10_vs_S0", "flag10_vs_S0_lo", "flag10_vs_S0_hi", "flag20_vs_S0", "flag20_vs_S0_lo",
        "flag20_vs_S0_hi", "auc_vs_cosine", "auc_vs_cosine_lo", "auc_vs_cosine_hi", "cut_wrong", "cut_correct",
        "cut_gain_vs_S0"]
for k in SETS:
    print(f"\n== {k}\n", res[res.set == k][show].to_string(index=False))
print(verdict.to_string(index=False))
print(sub.pivot(index="scenario", columns="subgroup", values="change").loc[SCEN].to_string())
print(sub[sub.scenario == "S0"][["subgroup", "wrong", "correct", "auc"]].to_string(index=False))
print(pd.DataFrame(caught).to_string(index=False))
print(pd.DataFrame(moves).to_string(index=False))
print(f"\nweight search: {len(V)} vectors; in-sample objective best {full_obj:.3f}, S0 {all_obj[s0_i]:.3f}")
print(summary.to_string())
print(cv.groupby("weights").mean().drop(columns="repeat").round(3).T.to_string())

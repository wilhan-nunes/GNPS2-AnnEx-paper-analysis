"""Label reliability and sensitivity to cutoffs and weights (rules: protocol.md). Existing outputs only.

Run: python -I -B analyze.py
"""
import numpy as np, pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
SEED, N_BOOT = 20261210, 2000
LABELS = ["Consistent evidence", "Inconclusive", "Inconsistent evidence"]
W0 = dict(support_fraction=0.40, cosine_consistency=0.20, max_cosine=0.15, tanimoto_score=0.15, shared_peaks_score=0.05, library_diversity_score=0.05)
log = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

def auc(flag, wrong):
    order = np.argsort(-flag, kind="stable"); f, y = flag[order], wrong[order]
    last = np.r_[f[1:] != f[:-1], True]
    tpr = np.r_[0, np.cumsum(y)[last] / y.sum()]; fpr = np.r_[0, np.cumsum(~y)[last] / (~y).sum()]
    return float(np.trapz(tpr, fpr))

def label_of(score, hi=80, lo=55):
    return np.where(score >= hi, LABELS[0], np.where(score >= lo, LABELS[1], LABELS[2]))

def boot_ci(values_by_group, groups, rng, stat):
    names = np.unique(groups); idx = [np.flatnonzero(groups == g) for g in names]
    draws = [np.concatenate([idx[i] for i in rng.integers(0, len(idx), len(idx))]) for _ in range(N_BOOT)]
    b = np.array([stat(values_by_group, d) for d in draws], float)
    return np.nanpercentile(b, [2.5, 97.5])

# ---------------------------------------------------------------- data
ev = pd.read_csv(ROOT / "glucuronide_dataset/data/evaluation_per_compound.csv")
comp = {m: pd.read_csv(ROOT / f"glucuronide_dataset/data/{m}_scores.csv") for m in ("pos", "neg")}
pr = pd.read_csv(ROOT / "plusrise_dataset/data/plusrise_app_scores.csv")
pq = pd.read_csv(ROOT / "glucuronide_dataset/perturbation/threshold/results/per_query.csv")
pq = pq[pq.threshold == 0.7].copy()
for c in ("hit", "app_exact", "app_formula"): pq[c] = pq[c].fillna(False).astype(bool)

# ---------------------------------------------------------------- analysis 1
say("=== ANALYSIS 1: share correct per label (planar structure; formula), 95% CI over compounds")
rng = np.random.default_rng(SEED); rows = []
def table(name, d, planar, formula, compound):
    d = d.reset_index(drop=True); g = compound.reset_index(drop=True).to_numpy()
    for lab in LABELS + ["Structure unknown"]:
        m = (d.label == lab).to_numpy()
        if not m.any(): continue
        r = dict(set=name, label=lab, n=int(m.sum()), planar_pct=round(100 * planar[m].mean(), 1), formula_pct=round(100 * formula[m].mean(), 1))
        if lab != "Structure unknown" and m.sum() >= 5:
            def stat(_, i, m=m): 
                s = m[i]; return planar[i][s].mean() * 100 if s.any() else np.nan
            r["planar_ci"] = list(np.round(boot_ci(None, g, rng, stat), 1))
        rows.append(r)
    mc, mi = (d.label == LABELS[0]).to_numpy(), (d.label == LABELS[2]).to_numpy()
    if mc.sum() >= 5 and mi.sum() >= 5:
        def diff(_, i):
            a, b = mc[i], mi[i]; return (planar[i][a].mean() - planar[i][b].mean()) * 100 if a.any() and b.any() else np.nan
        pt = (planar[mc].mean() - planar[mi].mean()) * 100; ci = boot_ci(None, g, rng, diff)
        cc = {l: planar[(d.label == l).to_numpy()].mean() for l in LABELS if (d.label == l).any()}
        ordered = len(cc) == 3 and cc[LABELS[0]] > cc[LABELS[1]] > cc[LABELS[2]] and ci[0] > 0
        say(f"{name}: consistent - inconsistent = {pt:+.1f} points [{ci[0]:+.1f}, {ci[1]:+.1f}] -> {'ordered' if ordered else 'not ordered'}")
for m in ("pos", "neg"):
    d = ev[ev["mode"] == m]
    table(f"glucuronide {m} (n={len(d)})", d, d.app_exact.to_numpy(bool), d.app_formula.to_numpy(bool), d.compound)
for (m, v), d in pq.groupby(["mode", "variant"], sort=False):
    d = d[d.hit & d.label.notna()]
    if len(d) >= 30 and v not in ("frag015",):
        table(f"perturbation {m} {v}", d, d.app_exact.to_numpy(bool), d.app_formula.to_numpy(bool), d.compound)
t1 = pd.DataFrame(rows); t1.to_csv(OUT / "label_reliability.csv", index=False)
say(t1.to_string(index=False))
# score bins
bins = [0, 40, 55, 70, 80, 90, 101]; names = ["<40", "40-55", "55-70", "70-80", "80-90", ">=90"]; rows = []
for m in ("pos", "neg"):
    d = ev[(ev["mode"] == m) & (ev.label != "Structure unknown")]
    b = pd.cut(d.score, bins, right=False, labels=names)
    for k, g in d.groupby(b, observed=True): rows.append(dict(set=f"glucuronide {m}", score_bin=k, n=len(g), planar_pct=round(100 * g.app_exact.mean(), 1), formula_pct=round(100 * g.app_formula.mean(), 1)))
t1b = pd.DataFrame(rows); t1b.to_csv(OUT / "reliability_by_score_bin.csv", index=False); say("\nBy score bin:\n" + t1b.to_string(index=False))
# lipid counts
li = []
try:
    s = pd.read_csv(ROOT / "lipid_standards/evaluation_per_standard.csv"); s = s[s.hit.astype(bool)]
    li.append("lipid standards (positive+negative): " + str(s.groupby("label").app_planar.agg(lambda x: f"{int((x.astype(str)=='True').sum())}/{len(x)} planar correct").to_dict()))
    h = pd.read_csv(ROOT / "lipid_heldout/evaluation_per_query.csv"); h = h[(h.condition == "present") & h.hit.astype(bool) & h.chain_resolved.astype(bool)]
    li.append("held-out lipids, chain-resolved, correct structure present: " + str(h.groupby("label").app_planar.agg(lambda x: f"{int((x.astype(str)=='True').sum())}/{len(x)} planar correct").to_dict()))
except Exception as e: li.append("lipid counts failed: " + repr(e))
say("\n" + "\n".join(li))

# ---------------------------------------------------------------- analysis 2a: cutoffs
say("\n=== ANALYSIS 2a: share of labels changed when the cutoffs move (excluding Structure unknown)")
shifts = [(75, 55), (85, 55), (80, 50), (80, 60), (75, 50), (85, 60)]
sets = {}
for m in ("pos", "neg"):
    d = ev[(ev["mode"] == m) & (ev.label != "Structure unknown")]; sets[f"glucuronide {m}"] = d.score.to_numpy(float)
d = pr[pr.confidence_label != "Structure unknown"]; sets["PlusRise"] = d.confidence_score.to_numpy(float)
for (m, v), d in pq.groupby(["mode", "variant"], sort=False):
    d = d[d.hit & d.label.notna() & (d.label != "Structure unknown")]
    if len(d) >= 30 and v != "frag015": sets[f"perturbation {m} {v}"] = d.score.to_numpy(float)
rows = []
for k, s in sets.items():
    base = label_of(s)
    rows.append(dict(set=k, n=len(s), **{f"{hi}/{lo}": round(100 * (label_of(s, hi, lo) != base).mean(), 1) for hi, lo in shifts}))
t2a = pd.DataFrame(rows); t2a.to_csv(OUT / "cutoff_shift_label_changes.csv", index=False); say(t2a.to_string(index=False))
say("range of label changes for a single cutoff moved by 5 points (all sets): %.1f to %.1f %%" % (t2a[["75/55", "85/55", "80/50", "80/60"]].min().min(), t2a[["75/55", "85/55", "80/50", "80/60"]].max().max()))

# ---------------------------------------------------------------- analysis 2b: flagging curve
say("\n=== ANALYSIS 2b: wrong vs correct planar annotations flagged (score < t)")
rows = []
def curve(name, wrong_scores, correct_scores):
    for t in range(30, 100, 5):
        rows.append(dict(set=name, t=t, wrong=len(wrong_scores), correct=len(correct_scores), wrong_flagged_pct=round(100 * (wrong_scores < t).mean(), 1), correct_flagged_pct=round(100 * (correct_scores < t).mean(), 1)))
for m in ("pos", "neg"):
    d = ev[(ev["mode"] == m) & (ev.label != "Structure unknown")]
    curve(f"glucuronide {m}", d[~d.app_exact].score.to_numpy(float), d[d.app_exact].score.to_numpy(float))
    c = pq[(pq["mode"] == m) & (pq.variant == "control") & pq.hit & (pq.label != "Structure unknown") & pq.label.notna()]
    r = pq[(pq["mode"] == m) & (pq.variant == "removed") & pq.hit & (pq.label != "Structure unknown") & pq.label.notna()]
    curve(f"removed compound {m}", r.score.to_numpy(float), c[c.app_exact].score.to_numpy(float))
t2b = pd.DataFrame(rows); t2b.to_csv(OUT / "flagging_curve.csv", index=False)
say(t2b[t2b.t.isin([40, 55, 65, 80, 90])].to_string(index=False))

# ---------------------------------------------------------------- analysis 2c: weights
say("\n=== ANALYSIS 2c: weight scenarios (recomputed from exported components)")
def rescore(d, w):
    w = pd.Series(w); w = w / w.sum()
    raw = 100 * sum(w[k] * d[k].to_numpy(float) for k in W0)
    s = np.clip(raw * d.mz_precision.to_numpy(float), 0, 100)
    unk = d.all_structures_unknown.astype(str).str.lower().eq("true").to_numpy()
    return np.where(unk, np.minimum(s * 0.5, 55), s), unk
ok = True
data = {}
for m in ("pos", "neg"):
    d = comp[m].merge(ev[ev["mode"] == m][["scan", "app_exact", "app_formula"]], on="scan")
    data[f"glucuronide {m}"] = d
data["PlusRise"] = pr.assign(app_exact=np.nan, app_formula=np.nan)
for k, d in data.items():
    s, _ = rescore(d, W0); match = (np.abs(s - d.confidence_score.to_numpy(float)) <= 0.06).mean()
    say(f"reproduction of the exported scores, {k}: {100*match:.2f}% within 0.06 points (n={len(d)})"); ok &= match >= 0.995
if not ok: say("STOP: recomputed scores do not reproduce the exported scores"); (OUT / "log.txt").write_text("\n".join(log)); raise SystemExit
scen = {"default": W0}
for k in W0:
    for sign, tag in ((1.2, "+20%"), (0.8, "-20%")): scen[f"{k} {tag}"] = {**W0, k: W0[k] * sign}
scen["equal weights"] = {k: 1 / 6 for k in W0}
rows = []
for k, d in data.items():
    base_s, unk = rescore(d, W0); base_l = label_of(base_s)
    use = ~unk
    if k != "PlusRise":
        wrong = ~d.app_exact.to_numpy(bool)
    for name, w in scen.items():
        s, _ = rescore(d, w); l = label_of(s)
        r = dict(set=k, scenario=name, labels_changed_pct=round(100 * (l[use] != base_l[use]).mean(), 1))
        if k != "PlusRise":
            r["auc"] = round(auc(100 - s[use], wrong[use]), 3); r["wrong_flagged_80_pct"] = round(100 * (s[use][wrong[use]] < 80).mean(), 1); r["correct_flagged_80_pct"] = round(100 * (s[use][~wrong[use]] < 80).mean(), 1)
        rows.append(r)
t2c = pd.DataFrame(rows)
for k in data:
    if k == "PlusRise": continue
    a0 = t2c[(t2c.set == k) & (t2c.scenario == "default")].auc.iloc[0]
    t2c.loc[t2c.set == k, "auc_change"] = (t2c[t2c.set == k].auc - a0).round(3)
t2c["sensitive"] = (t2c.labels_changed_pct > 10) | (t2c.auc_change.abs() > 0.03)
t2c.to_csv(OUT / "weight_scenarios.csv", index=False); say(t2c.to_string(index=False))
say("\nscenarios called sensitive:", t2c[t2c.sensitive & (t2c.scenario != "default")][["set", "scenario", "labels_changed_pct", "auc_change"]].to_dict("records"))
(OUT / "log.txt").write_text("\n".join(log))

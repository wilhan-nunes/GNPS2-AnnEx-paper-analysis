"""Summary tables of the held-out lipid test (rules: protocol.md)."""
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent
SEED, N_BOOT = 20261209, 2000
d = pd.read_csv(HERE / "evaluation_per_query.csv")
for c in ("hit", "app_class", "top_class", "app_formula", "top_formula", "app_planar", "top_planar", "app_has_structure", "correct_in_hits", "chain_resolved"):
    d[c] = d[c].fillna(False).astype(bool)
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30)
P, A = d[d.condition == "present"].set_index("query"), d[d.condition == "absent"].set_index("query")
def pct(x, n): return f"{int(x)} ({100*x/n:.0f}%)" if n else "-"
print("== PRESENT: n queries", len(P), "| with a hit", int(P.hit.sum()), "| chain-resolved", int(P.chain_resolved.sum()), "with a hit", int((P.chain_resolved & P.hit).sum()))
H = P[P.hit]; C = P[P.chain_resolved]; CH = C[C.hit]
for lvl in ("class", "formula"):
    print(f"  {lvl}: app {pct(P[f'app_{lvl}'].sum(), len(P))} of all | top {pct(P[f'top_{lvl}'].sum(), len(P))} | of those with a hit: app {pct(H[f'app_{lvl}'].sum(), len(H))}, top {pct(H[f'top_{lvl}'].sum(), len(H))}")
print(f"  planar (chain-resolved only): app {pct(C.app_planar.sum(), len(C))} of {len(C)} | top {pct(C.top_planar.sum(), len(C))} | with a hit: app {pct(CH.app_planar.sum(), len(CH))}, top {pct(CH.top_planar.sum(), len(CH))} | correct structure among hits {pct(C.correct_in_hits.sum(), len(C))}")
print("  hit rate by class:", {c: f"{int(g.hit.sum())}/{len(g)}" for c, g in P.groupby("cls")})
print("  hit rate by family:", {c: f"{int(g.hit.sum())}/{len(g)}" for c, g in P.groupby("family")})
print("\n  labels (present, queries with a hit):", H.label.value_counts().to_dict())
print(pd.crosstab(H.cls, H.label))
for lab, g in H.groupby("label"):
    gc = g[g.chain_resolved]
    print(f"   {lab:22} n={len(g):3} | class right {int(g.app_class.sum())}, formula right {int(g.app_formula.sum())} | chain-resolved n={len(gc)}: planar right {int(gc.app_planar.sum())}")
print("  app has a structure for its selected hit:", pct(H.app_has_structure.sum(), len(H)))
print("\n== ABSENT: queries with a hit", int(A.hit.sum()), "of", len(A))
HA = A[A.hit]
print("  labels:", HA.label.value_counts().to_dict(), "| class right", pct(HA.app_class.sum(), len(HA)), "| formula right", pct(HA.app_formula.sum(), len(HA)), "| planar right (should be ~0):", int(HA.app_planar.sum()))
print("  by class:"); print(pd.crosstab(HA.cls, HA.label))
w = HA[HA.app_has_structure]; print("  wrong answers with a structure (assessable):", len(w), "labels:", w.label.value_counts().to_dict())
print("\n== FLAGGING: wrong (absent) vs correct (present), chain-resolved queries with a hit in the condition")
wr = A[A.chain_resolved & A.hit & A.app_has_structure & (A.label != "Structure unknown")]
co = P[P.chain_resolved & P.hit & P.app_planar & (P.label != "Structure unknown")]
print("  wrong", len(wr), "correct", len(co))
def auc(flag, wrong):
    order = np.argsort(-flag, kind="stable"); f, y = flag[order], wrong[order]
    last = np.r_[f[1:] != f[:-1], True]
    tpr = np.r_[0, np.cumsum(y)[last] / y.sum()]; fpr = np.r_[0, np.cumsum(~y)[last] / (~y).sum()]
    return np.trapz(tpr, fpr)


def flagging(wr, co, label):
    u = pd.concat([wr.assign(wrong=True), co.assign(wrong=False)])
    y = u.wrong.to_numpy(bool); comp = u.compound.to_numpy(); names = np.unique(comp)
    idx = [np.flatnonzero(comp == c) for c in names]; rng = np.random.default_rng(SEED)
    draws = [np.concatenate([idx[i] for i in rng.integers(0, len(idx), len(idx))]) for _ in range(N_BOOT)]
    res, boots = {}, {}
    for m in ("app", "cosine", "gap"):
        x = u[f"f_{m}"].to_numpy(float); res[m] = auc(x, y)
        boots[m] = np.array([auc(x[i], y[i]) if y[i].any() and (~y[i]).any() else np.nan for i in draws])
    print(f"  {label}: wrong {int(y.sum())}, correct {int((~y).sum())}, compounds {len(names)}")
    print("   AUC app %.3f [%.2f, %.2f] | cosine %.3f [%.2f, %.2f] | gap %.3f [%.2f, %.2f]" % tuple(v for m in ("app", "cosine", "gap") for v in (res[m], *np.nanpercentile(boots[m], [2.5, 97.5]))))
    for m in ("cosine", "gap"):
        lo, hi = np.nanpercentile(boots["app"] - boots[m], [2.5, 97.5]); print(f"   app - {m}: {res['app']-res[m]:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    fl = (u.label != "Consistent evidence").to_numpy()
    print(f"   at the default cutoffs: wrong flagged {100*fl[y].mean():.0f}%, correct flagged {100*fl[~y].mean():.0f}%; wrong labelled consistent {int((~fl[y]).sum())} of {int(y.sum())}")

if len(wr) >= 15 and len(co) >= 15:
    flagging(wr, co, "chain-resolved, planar")
    for c, g in wr.groupby("cls"):
        k = co[co.cls == c]
        print(f"  class {c}: wrong {len(g)}, correct {len(k)}" + ("" if len(g) >= 15 and len(k) >= 15 else " (fewer than 15: counts only)"))
else:
    print("  fewer than 15 wrong or 15 correct annotations: counts only (rule in protocol.md)")
print("\n== ABSENT, all queries with a structure-bearing answer: labels of wrong planar answers:", w.label.value_counts().to_dict())
print("  share labelled Consistent evidence among all wrong answers with a hit (incl. unknown):", pct((HA.label == "Consistent evidence").sum(), len(HA)))

"""Positive mode with and without the multiplex synthesis library; grading as in ../scripts/evaluate.py.

Run: python -I -B compare.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
src = (ROOT / "scripts/evaluate.py").read_text()
ev = {"__file__": str(ROOT / "scripts/evaluate.py"), "__name__": "evaluate"}
exec(compile(src[:src.rindex("\nmain()")], "evaluate.py", "exec"), ev)
auc, SEED, N_BOOT = ev["auc"], ev["SEED"], ev["N_BOOT"]

every = {"with": pd.read_csv(ROOT / "data/evaluation_per_compound.csv").query("mode == 'pos'")}
ev["ROOT"] = HERE  # same function, data of the job without the synthesis library
n = ev["evaluate"]("pos", "POS", 1)
every["without"] = n.sort_values(["area", "scan"], ascending=[False, True]).drop_duplicates(["mode", "compound"])
every["without"].to_csv(HERE / "data/evaluation_per_compound.csv", index=False)
common = set(every["with"].compound) & set(every["without"].compound)
rng = np.random.default_rng(SEED)


def boot(t):
    return [rng.integers(0, len(t), len(t)) for _ in range(N_BOOT)]


def summary(name, t, denominator):
    r = dict(set=name, evaluated=len(t))
    for col in ("app_formula", "top_formula", "app_exact", "top_exact", "pool_exact"):
        r[col + "_n"] = int(t[col].sum())
        r[col + "_pct"] = round(100 * t[col].sum() / denominator, 1)
    k = t[t.label != "Structure unknown"]
    wrong, w = ~k.app_exact.to_numpy(bool), np.ones(len(k))
    flagged = (k.label != "Consistent evidence").to_numpy()
    r.update(wrong=int(wrong.sum()), correct=int((~wrong).sum()), wrong_flagged=round(100 * flagged[wrong].mean(), 1),
             correct_flagged=round(100 * flagged[~wrong].mean(), 1))
    idx, boots = boot(k), {}
    for m in ("app", "cosine", "gap"):
        x = k[f"f_{m}"].to_numpy(float)
        r[f"auc_{m}"] = round(auc(x, wrong, w), 3)
        boots[m] = np.array([auc(x[i], wrong[i], w[i]) for i in idx])
        r[f"auc_{m}_ci"] = np.percentile(boots[m], [2.5, 97.5]).round(2).tolist()
    for m in ("cosine", "gap"):
        r[f"app_minus_{m}"] = round(r["auc_app"] - r[f"auc_{m}"], 3)
        r[f"app_minus_{m}_ci"] = np.percentile(boots["app"] - boots[m], [2.5, 97.5]).round(3).tolist()
    r["labels"] = t.label.value_counts().to_dict()
    return r


rows = [summary(f"{k}: own set", t, len(t)) for k, t in every.items()]
rows += [summary(f"{k}: compounds in both", t[t.compound.isin(common)], len(common)) for k, t in every.items()]
union = set(every["with"].compound) | set(every["without"].compound)
rows += [summary(f"{k}: of all {len(union)} compounds in either", t, len(union)) for k, t in every.items()]
out = pd.DataFrame(rows)
out.to_csv(HERE / "data/comparison.csv", index=False)
print(out.set_index("set").T.to_string())
print("compounds with a hit only with the library:", len(set(every["with"].compound) - set(every["without"].compound)),
      "| only without:", len(set(every["without"].compound) - set(every["with"].compound)))
lost = every["with"][~every["with"].compound.isin(every["without"].compound)]
print("lost compounds: app structure correct with library", int(lost.app_exact.sum()), "of", len(lost))

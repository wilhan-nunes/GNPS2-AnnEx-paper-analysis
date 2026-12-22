"""Added after seeing the scenario results (not in the protocol): effect of the m/z penalty and its tolerance.

Run from this folder after scenarios.py: python -I -B posthoc.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
src = (HERE / "scenarios.py").read_text()
# reuse the setup, components and metrics; skip the scenario evaluation and weight search
src = src[:src.index('res = pd.concat([evaluate(d[m])')]
exec(compile(src, "scenarios.py", "exec"))

rows = []
for r in d.to_dict("records"):
    v, scan = r["variant"], r["scan"]
    g, a = H[(v, scan)], A.loc[(v, scan)]
    f, mz, unknown = components(v, scan, a.support_group)
    med = np.median(g[g.group == a.support_group].ppm.astype(float))
    mz_inst = 1.0 if med <= (15 if r["arm"] == "lipid" else 5) else 0.7
    sim = (1.0 if r["status"] == "unassessed" else None)
    chosen = r["cosine_flag"]
    out = dict(arm=r["arm"], median_ppm=med, penalised=mz < 1, penalised_inst=mz_inst < 1)
    for label, m in (("as run", mz), ("QTOF 15 ppm for lipids", mz_inst), ("no penalty", 1.0)):
        out[f"S0, {label}"] = finish(100 * m * float(S0W[:6] @ f), unknown)
        out[f"max cosine only, {label}"] = round(100 * m * f[3], 1)
    rows.append(out)
e = pd.concat([d.reset_index(drop=True), pd.DataFrame(rows).drop(columns="arm")], axis=1)
names = [c for c in rows[0] if c.startswith(("S0,", "max cosine"))]
res = []
for k, sel in SETS.items():
    t = e[sel & e.status.isin(["correct", "wrong"])]
    wrong = (t.status == "wrong").to_numpy()
    for n in names + ["cosine baseline"]:
        flag = t.cosine_flag if n == "cosine baseline" else 100 - t[n]
        auc, f10, f20 = metrics(flag.to_numpy(float), wrong)
        res.append(dict(set=k, scoring=n, wrong=int(wrong.sum()), correct=int((~wrong).sum()), auc=round(auc, 3),
                        flag10=round(f10, 3), flag20=round(f20, 3)))
res = pd.DataFrame(res)
res.to_csv(HERE / "results/posthoc_mz.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(res.to_string(index=False))
t = e[SETS["P3"] & e.status.isin(["correct", "wrong"])]
print(t.groupby(["arm", "status"])[["penalised", "penalised_inst"]].agg(["sum", "size"]).to_string())

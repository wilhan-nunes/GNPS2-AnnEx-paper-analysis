"""Post hoc (not in RULES.md): the manuscript's baselines and flag rates on the new MSMLS runs."""
import csv, json, numpy as np, pandas as pd
src = open("evaluate.py").read()
exec(src.split("# ---------- truth units")[0])
exec(src[src.index("def auc("):src.index("def summarise(")])
x = pd.read_csv("per_standard_results.csv")
out = {}
for mode in ("pos", "neg"):
    s = x[(x["mode"] == mode) & (x.libs == "all") & (x.group == "main") & (x.status == "scored") & x.in_hits].copy()
    want = {int(float(f)) for f in s.feature}
    hits = {}
    for r in csv.DictReader(open(f"inputs/{mode}_merged_feature_library_search_results.tsv"), delimiter="\t"):
        if int(r["query_scan"]) in want:
            hits.setdefault(int(r["query_scan"]), []).append((planar(r["SMILES"], r["INCHI"], r["INCHIAUX"]), float(r["cosine"])))
    app = {str(r["scan"]): r["app_hit"] for r in json.load(open(f"scores_{mode}_all.json"))}
    sel, gap = [], []
    for f in s.feature:
        f = int(float(f)); a = app[str(f)]; k = planar(a["smiles"], a["inchi"], a["inchikey"])
        own = max(c for h, c in hits[f] if h == k); other = [c for h, c in hits[f] if h != k]
        sel.append(own); gap.append(own - max(other, default=0))
    ok = s.app_ok.astype(bool).values
    def boot(a, b, n=2000):
        g = np.random.default_rng(1); d = []
        for _ in range(n):
            i = g.integers(0, len(ok), len(ok))
            u, v = auc(np.array(a)[i], ok[i]), auc(np.array(b)[i], ok[i])
            if u is not None: d.append(u - v)
        return [round(float(q), 3) for q in np.percentile(d, [2.5, 97.5])]
    sc = s.score.values
    out[mode] = dict(n=len(s), wrong=int((~ok).sum()), auc_score=auc(sc, ok), auc_cosine_selected=auc(sel, ok), auc_cosine_gap=auc(gap, ok),
                     score_minus_cosine_95ci=boot(sc, sel), score_minus_gap_95ci=boot(sc, gap),
                     flagged_below_80=dict(wrong=f"{int((sc[~ok] < 80).sum())}/{int((~ok).sum())}", correct=f"{int((sc[ok] < 80).sum())}/{int(ok.sum())}"),
                     same_structure_as_top_cosine=None)
    del out[mode]["same_structure_as_top_cosine"]
json.dump(out, open("posthoc_baselines.json", "w"), indent=1); print(json.dumps(out, indent=1))

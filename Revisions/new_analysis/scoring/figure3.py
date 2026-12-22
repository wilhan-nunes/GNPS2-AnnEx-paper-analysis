"""Replacement Figure 3 (MSMLS, both modes) from the saved results. Run from scoring/."""
import csv, json, math, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
src = open("evaluate.py").read()
exec(src.split("# ---------- truth units")[0])
x = pd.read_csv("per_standard_results.csv")
classes = ["Consistent evidence", "Inconclusive", "Inconsistent evidence"]; short = ["Consistent", "Inconclusive", "Inconsistent"]
modes = [("pos", "Positive"), ("neg", "Negative")]; data = {}
for m, _ in modes:
    s = x[(x["mode"] == m) & (x.libs == "all") & (x.group == "main") & (x.status == "scored") & x.in_hits].copy()
    hits = {}
    for r in csv.DictReader(open(f"inputs/{m}_merged_feature_library_search_results.tsv"), delimiter="\t"):
        hits.setdefault(int(r["query_scan"]), []).append((planar(r["SMILES"], r["INCHI"], r["INCHIAUX"]), float(r["cosine"])))
    app = {str(r["scan"]): r["app_hit"] for r in json.load(open(f"scores_{m}_all.json"))}
    sel, gap = [], []
    for f in s.feature.astype(float).astype(int):
        a = app[str(f)]; k = planar(a["smiles"], a["inchi"], a["inchikey"])
        own = max(c for h, c in hits[f] if h == k); sel.append(own); gap.append(own - max([c for h, c in hits[f] if h != k], default=0))
    s["sel"], s["gap"] = sel, gap; s["ok"] = s.app_ok.astype(str) == "True"; s["cok"] = s.cos_ok.astype(str) == "True"; data[m] = s

def roc(v, ok):
    v = np.asarray(v); wrong = ~ok; t = [-np.inf] + sorted(set(v)) + [np.inf]
    fpr = [(v[ok] < c).mean() for c in t]; tpr = [(v[wrong] < c).mean() for c in t]
    return fpr, tpr, np.trapz(tpr, fpr)

fig, ax = plt.subplots(2, 4, figsize=(16, 7.6))
col = {"pos": "#3b6fb6", "neg": "#d98232"}; w = 0.38; i = np.arange(3)
for row, (m, name) in enumerate(modes):
    s = data[m]; n = [int((s.label == c).sum()) for c in classes]; k = [int(s[s.label == c].ok.sum()) for c in classes]
    a = ax[row, 0]; a.bar(i, k, color=col[m], label="correct"); a.bar(i, np.subtract(n, k), bottom=k, color="#c9c9c9", label="wrong")
    for j in range(3): a.text(j, n[j], f"{k[j]}/{n[j]}", ha="center", va="bottom", fontsize=9)
    a.set_xticks(i, short); a.set_ylabel(f"{name} mode\nstandards"); a.legend(frameon=False, fontsize=9); a.set_ylim(0, max(n) * 1.15)
    a = ax[row, 1]
    for j in range(3):
        p = k[j] / n[j]; z = 1.959964; d = 1 + z*z/n[j]; c = (p + z*z/(2*n[j])) / d; h = z*math.sqrt(p*(1-p)/n[j] + z*z/(4*n[j]**2)) / d
        a.bar(j, 100*p, color=col[m]); a.errorbar(j, 100*p, yerr=[[100*(p-c+h)], [100*(c+h-p)]], color="black", capsize=3)
    a.set_xticks(i, short); a.set_ylim(0, 105); a.set_ylabel("correct (%)")
    a = ax[row, 2]
    t = np.array([[((s.cok == c) & (s.ok == o)).sum() for o in (True, False)] for c in (True, False)])
    a.imshow(t, cmap="Blues")
    for r in range(2):
        for c in range(2): a.text(c, r, t[r, c], ha="center", va="center", color="white" if t[r, c] > t.max()/2 else "black", fontsize=13)
    a.set_xticks([0, 1], ["correct", "wrong"]); a.set_yticks([0, 1], ["correct", "wrong"]); a.set_xlabel("checker"); a.set_ylabel("highest cosine")
    a = ax[row, 3]
    for v, lab, sty in [(s.score, "checker score", "-"), (s.sel, "cosine", "--"), (s.gap, "cosine gap", ":")]:
        f, tp, au = roc(v, s.ok.values); a.plot(f, tp, sty, color="black" if lab != "checker score" else col[m], label=f"{lab} (AUC {au:.2f})")
    a.plot([0, 1], [0, 1], color="#bbbbbb", lw=0.8); a.legend(frameon=False, fontsize=9, loc="lower right")
    a.set_xlabel("correct annotations flagged"); a.set_ylabel("wrong annotations flagged")
for j, l in enumerate("abcd"): ax[0, j].set_title(l, loc="left", fontweight="bold")
for a in ax[:, [0, 1, 3]].flat: a.spines[["top", "right"]].set_visible(False)
plt.tight_layout(); plt.savefig("figure3_msmls.svg"); plt.savefig("figure3_msmls.png", dpi=200)

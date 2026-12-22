"""Part A: sensitivity of evidence classes to cutoffs, weights and the mass penalty.

Run: python part_a.py   (numpy, pandas, rdkit)
Input: data/*_scores.csv from export_app_scores.py. Scores are rebuilt from the
exported components, and the rebuild is checked against the app before use.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
DATA, OUT = HERE / "data", HERE / "results"
TRUTH = HERE.parent / "MSMLS_lib/data/ground_truth/MSMLS_Standards.tsv"
SETS = {"standards": "Standards (185)", "plusrise": "PlusRise (1,348)"}
COMP = ["support_fraction", "tanimoto_score", "cosine_consistency", "max_cosine",
        "shared_peaks_score", "library_diversity_score"]
NAMES = ["Structure agreement", "Tanimoto", "Cosine consistency", "Max cosine",
         "Shared peaks", "Library diversity"]
W = np.array([40, 15, 20, 15, 5, 5]) / 100
CLASSES = ["Consistent", "Inconclusive", "Inconsistent", "Structure unknown"]


def penalty(ppm, kind, t=5.0):
    p = np.nan_to_num(ppm, nan=0.0)
    if kind == "none":
        f = np.ones_like(p)
    elif kind == "step":          # current default
        f = np.where(p <= t, 1.0, 0.7)
    elif kind == "gaussian":      # SI text; the app's non-default mode
        f = 0.7 + 0.3 * np.exp(-np.maximum(0, p - t) ** 2 / (2 * 10.0 ** 2))
    elif kind == "exponential":   # June 2026 rule, used for submitted Figures 5-6
        f = np.maximum(0.5, np.exp(-p / 10.0))
    return np.where(np.isnan(ppm), 1.0, f)


def score(d, w=W, kind="step", t=5.0):
    s = 100 * d[COMP].to_numpy() @ (w / w.sum()) * penalty(d.median_abs_ppm_error.to_numpy(float), kind, t)
    return np.where(d.all_structures_unknown, np.minimum(s * 0.5, 55), s)


def classify(d, s, hi=80.0, lo=55.0):
    c = np.where(s >= hi, 0, np.where(s >= lo, 1, 2))
    return np.where(d.all_structures_unknown, 3, c)


def counts(c):
    return {n: int((c == i).sum()) for i, n in enumerate(CLASSES)}


def load(name):
    d = pd.read_csv(DATA / f"{name}_scores.csv")
    for kind, suffix in (("step", ""), ("gaussian", "_gaussian")):
        app = pd.read_csv(DATA / f"{name}_scores{suffix}.csv").set_index("scan").loc[d.scan]
        s = score(d, kind=kind)
        err = np.abs(s - app.confidence_score.to_numpy()).max()
        label = app.confidence_label.str.replace(" evidence", "").to_numpy()
        bad = int((np.array(CLASSES)[classify(d, s)] != label).sum())
        print(f"check {name} {kind}: max score error {err:.3f}, class mismatches {bad}")
        assert err < 0.08 and bad <= 1, "rebuilt scores do not match the app"
    return d


def main():
    OUT.mkdir(exist_ok=True)
    data = {n: load(n) for n in SETS}
    cut, wt, rnd, pen = [], [], [], []
    for name, d in data.items():
        s = score(d)
        base = classify(d, s)
        change = lambda c: round(100 * float((c != base).mean()), 1)
        for which, values in (("upper", [70, 75, 78, 82, 85, 90]), ("lower", [45, 50, 53, 57, 60, 65])):
            for v in values:
                c = classify(d, s, hi=v) if which == "upper" else classify(d, s, lo=v)
                cut.append(dict(dataset=name, cutoff=which, value=v, changed_pct=change(c), **counts(c)))
        for i, comp in enumerate(NAMES):
            for factor in (0.0, 0.5, 0.75, 1.25, 1.5):
                w = W.copy()
                w[i] *= factor
                c = classify(d, score(d, w))
                wt.append(dict(dataset=name, component=comp, factor=factor, changed_pct=change(c), **counts(c)))
        rng = np.random.default_rng(0)
        for spread in (0.25, 0.5):
            draws = np.array([classify(d, score(d, W * rng.uniform(1 - spread, 1 + spread, 6)))
                              for _ in range(10000)])
            per_draw = 100 * (draws != base).mean(axis=1)
            stable = (draws == base).mean(axis=0)
            rnd.append(dict(dataset=name, spread=spread, median_changed_pct=round(float(np.median(per_draw)), 1),
                            p95_changed_pct=round(float(np.percentile(per_draw, 95)), 1),
                            features_same_in_95pct_of_draws=round(100 * float((stable >= 0.95).mean()), 1)))
        for kind in ("none", "step", "gaussian", "exponential"):
            for t in ([5] if kind in ("none", "exponential") else [2, 5, 15, 25]):
                c = classify(d, score(d, kind=kind, t=t))
                pen.append(dict(dataset=name, penalty=kind, tolerance=t, changed_vs_current_pct=change(c), **counts(c)))
        ppm = d.median_abs_ppm_error
        print(f"\n== {SETS[name]}: {counts(base)}")
        print("ppm quantiles 50/75/90/95/99:", ppm.quantile([.5, .75, .9, .95, .99]).round(2).tolist(),
              "| share above 2/5/15/25 ppm:", [round(100 * float((ppm > t).mean()), 1) for t in (2, 5, 15, 25)])
        for v in (80, 55):
            print(f"within 2 points of {v}: {100 * float((np.abs(s - v) <= 2).mean()):.1f}%")
    tables = {"cutoffs": cut, "weights_one_at_a_time": wt, "weights_random": rnd, "mass_penalty": pen}
    for n, rows in tables.items():
        t = pd.DataFrame(rows)
        t.to_csv(OUT / f"{n}.csv", index=False)
        print(f"\n--- {n}\n{t.to_string(index=False)}")

    # standards only: where do annotations that disagree with the reference SMILES fall?
    d = data["standards"]
    ref = pd.read_csv(TRUTH, sep="\t").set_index("id_Mzmine")
    def key(smiles):
        m = Chem.MolFromSmiles(smiles)
        Chem.RemoveStereochemistry(m)
        return Chem.MolToInchiKey(m)[:14]
    wrong = d.structure_key.to_numpy() != np.array([key(ref.at[x, "SMILES"]) for x in d.scan])
    rows = []
    for kind in ("none", "step", "gaussian", "exponential"):
        s = score(d, kind=kind)
        c = classify(d, s)
        for i, n in enumerate(CLASSES[:3]):
            rows.append(dict(penalty=kind, evidence_class=n, matching=int(((c == i) & ~wrong).sum()),
                             not_matching=int(((c == i) & wrong).sum())))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "standards_agreement.csv", index=False)
    print(f"\n--- standards, strict first-block agreement ({int((~wrong).sum())}/{len(d)})\n{t.to_string(index=False)}")
    x = d.loc[wrong, ["scan", "top_compound", "median_abs_ppm_error"]].copy()
    for kind in ("step", "gaussian", "exponential"):
        x[kind] = score(d, kind=kind)[wrong].round(1)
    print(x.to_string(index=False))


if __name__ == "__main__":
    main()

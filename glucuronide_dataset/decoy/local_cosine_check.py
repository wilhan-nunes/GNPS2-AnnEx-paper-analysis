"""DRAFT, not yet run on data. Local check of the zero-hit decoy search (rules: protocol.md, section "Local cosine check").
Usage: local_cosine_check.py selftest | local_cosine_check.py run"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "perturbation_pilot"))
from common import read_mgf, LIBS

HERE = Path(__file__).resolve().parent
PERT = HERE.parent / "perturbation"
TOL, PREC_TOL, MIN_PEAKS = 0.01, 0.01, 4


def cosine(q, l):
    """Greedy one-to-one matching, sqrt intensities, unit norm. q, l: arrays (n, 2). Returns (cosine, matched peaks)."""
    if len(q) == 0 or len(l) == 0:
        return 0.0, 0
    qi, li = np.sqrt(q[:, 1]), np.sqrt(l[:, 1])
    qi, li = qi / np.linalg.norm(qi), li / np.linalg.norm(li)
    d = np.abs(q[:, 0][:, None] - l[:, 0][None, :])
    iq, il = np.where(d <= TOL)
    order = np.argsort(-(qi[iq] * li[il]), kind="stable")
    usedq, usedl, score, n = set(), set(), 0.0, 0
    for k in order:
        a, b = iq[k], il[k]
        if a in usedq or b in usedl:
            continue
        usedq.add(a); usedl.add(b); score += qi[a] * li[b]; n += 1
    return float(score), n


def library_by_precursor(precs):
    """All positive-mode library spectra whose precursor is within PREC_TOL of any query precursor."""
    precs = np.sort(np.unique(precs))
    out = {}
    for f in sorted(LIBS.glob("*.mgf")):
        for head, pk in read_mgf(f):
            if head.get("IONMODE", "").lower() != "positive" or len(pk) < 3:
                continue
            try:
                p = float(head["PEPMASS"].split()[0])
            except Exception:
                continue
            i = np.searchsorted(precs, p)
            for j in (i - 1, i):
                if 0 <= j < len(precs) and abs(precs[j] - p) <= PREC_TOL:
                    out.setdefault(float(precs[j]), []).append((f.stem, np.array(pk)))
    return out


def best(q, prec, lib):
    b = (0.0, 0)
    for _, l in lib.get(prec, []):
        c, n = cosine(q, l)
        if n >= MIN_PEAKS and c > b[0]:
            b = (c, n)
    return b


def run():
    smap = dict(l.split("\t")[:2] for l in open(PERT / "scan_map_pos.tsv").read().splitlines()[1:])
    ctrl = {h["SCANS"]: (float(h["PEPMASS"].split()[0]), np.array(pk)) for h, pk in read_mgf(PERT / "glucuronide_perturbed_pos.mgf") if smap.get(h["SCANS"]) == "control"}
    dec = [(h["SCANS"], float(h["PEPMASS"].split()[0]), np.array(pk)) for h, pk in read_mgf(HERE / "decoys_pos.mgf")]
    lib = library_by_precursor([p for p, _ in ctrl.values()])
    print("library spectra within precursor tolerance:", sum(len(v) for v in lib.values()))
    # calibration: local best cosine of the control queries against the EB search of the same queries
    eb = pd.read_csv(HERE.parent / "data/task/perturbed_pos_top10.tsv", sep="\t", dtype=str)
    eb["c"] = eb.cosine.astype(float)
    ebtop = eb[eb.query_scan.isin(ctrl)].groupby("query_scan").c.max()
    cal = pd.DataFrame([(s, best(q, p, lib)[0], ebtop.get(s, np.nan)) for s, (p, q) in ctrl.items()], columns=["scan", "local", "eb"])
    cal.to_csv(HERE / "local_cosine_calibration.csv", index=False)
    has = cal.dropna()
    print(f"calibration: {len(has)} control queries with an EB hit; correlation {has.local.corr(has.eb):.3f}; "
          f"|local - EB| <= 0.05 in {100 * (abs(has.local - has.eb) <= 0.05).mean():.1f}%; local lower by > 0.05 in {100 * ((has.eb - has.local) > 0.05).mean():.1f}%")
    res = [(s, *best(q, p, lib)) for s, p, q in dec]
    r = pd.DataFrame(res, columns=["scan", "max_cosine", "matched"])
    r.to_csv(HERE / "local_cosine_decoys.csv", index=False)
    print("decoys:", len(r), "| max local cosine over all decoys:", round(r.max_cosine.max(), 3))
    for t in (0.3, 0.4, 0.5, 0.6, 0.7):
        print(f"  decoys with local cosine >= {t} (>= {MIN_PEAKS} matched peaks):", int((r.max_cosine >= t).sum()))


def selftest():
    q = np.array([[100.0, 10], [150.0, 40], [200.0, 90], [250.0, 5], [300.0, 20]])
    assert abs(cosine(q, q)[0] - 1.0) < 1e-9 and cosine(q, q)[1] == 5
    assert cosine(q, q + np.array([0.5, 0]))[0] == 0.0
    assert cosine(q, np.array([[100.005, 10], [900.0, 5]]))[1] == 1
    shifted = q.copy(); shifted[:, 0] += 0.005
    assert cosine(q, shifted)[1] == 5
    print("selftest OK")


if __name__ == "__main__":
    selftest() if sys.argv[1] == "selftest" else run()

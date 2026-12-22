"""Write the perturbed query spectra described in protocol.md.

Run: python -I -B make_spectra.py
Writes glucuronide_perturbed_{pos,neg}.mgf and scan_map_{pos,neg}.tsv next to this script.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SEED = 20261207
VARIANTS = ["control", "loss25", "loss50", "noise50", "noise150", "jitter", "chimera25", "chimera50", "frag008",
            "frag015", "prec7"]


def read(path, wanted):
    out, head, peaks = {}, {}, []
    for line in open(path):
        line = line.strip()
        if line == "BEGIN IONS":
            head, peaks = {}, []
        elif line == "END IONS":
            if int(head["SCANS"]) in wanted:
                p = np.array(peaks, float)
                out[int(head["SCANS"])] = (float(head["PEPMASS"].split()[0]), head, p[p[:, 1] > 0])
        elif line and line[0].isdigit():
            peaks.append(line.split()[:2])
        elif "=" in line:
            k, v = line.split("=", 1)
            head[k] = v
    return out


def merge(p, tol=0.002):
    p = p[np.argsort(p[:, 0])]
    out = [list(p[0])]
    for mz, i in p[1:]:
        if mz - out[-1][0] <= tol:
            out[-1] = [(out[-1][0] * out[-1][1] + mz * i) / (out[-1][1] + i), out[-1][1] + i]
        else:
            out.append([mz, i])
    return np.array(out)


def perturb(variant, mz, p, partner, rng):
    p = p.copy()
    fragment = p[:, 0] < mz - 1.6
    if variant.startswith("loss"):
        idx = np.flatnonzero(fragment)
        drop = rng.choice(idx, int(round(len(idx) * int(variant[4:]) / 100)), replace=False)
        p = np.delete(p, drop, axis=0)
    elif variant.startswith("noise"):
        n = int(round(len(p) * int(variant[5:]) / 100))
        new = np.c_[rng.uniform(50, max(51, mz - 2), n), rng.uniform(0.005, 0.05, n) * p[:, 1].max()]
        p = np.vstack([p, new])
    elif variant == "jitter":
        p[:, 1] *= np.exp(rng.normal(0, 0.5, len(p)))
    elif variant.startswith("chimera"):
        f = int(variant[7:]) / 100
        q = partner.copy()
        p[:, 1] *= (1 - f) / p[:, 1].sum()
        q[:, 1] *= f / q[:, 1].sum()
        p = merge(np.vstack([p, q]))
        p[:, 1] *= 1e6 / p[:, 1].max()
    elif variant.startswith("frag"):
        d = int(variant[4:]) / 1000
        p[fragment, 0] += rng.choice([-d, d], int(fragment.sum()))
    return p[np.argsort(p[:, 0])]


def main():
    ev = pd.read_csv(ROOT / "data/evaluation_per_compound.csv")
    rng = np.random.default_rng(SEED)
    for mode in ("pos", "neg"):
        t = ev[ev["mode"] == mode].sort_values("scan")
        spec = read(ROOT / f"data/task/{mode}.mgf", set(t.scan))
        formula = {r.scan: r.compound.split("|")[1] for r in t.itertuples()}
        partners = {}
        for s in t.scan:
            mz = spec[s][0]
            ok = [o for o in t.scan if o != s and abs(spec[o][0] - mz) <= 1.0 and formula[o] != formula[s]]
            partners[s] = int(rng.choice(ok)) if ok else None
        rows, n = [], 0
        with open(HERE / f"glucuronide_perturbed_{mode}.mgf", "w") as out:
            for variant in VARIANTS:
                for s in t.scan:
                    mz, head, peaks = spec[s]
                    partner = partners[s]
                    if variant.startswith("chimera") and partner is None:
                        continue
                    p = perturb(variant, mz, peaks, spec[partner][2] if partner else None, rng)
                    new_mz = mz * (1 + 7e-6) if variant == "prec7" else mz
                    n += 1
                    rows.append((n, variant, s, partner if variant.startswith("chimera") else "", round(new_mz, 5),
                                 len(peaks), len(p)))
                    out.write(f"BEGIN IONS\nTITLE={variant}_feature{s}\nSCANS={n}\nPEPMASS={new_mz:.5f}\n"
                              f"CHARGE={'1+' if mode == 'pos' else '1-'}\nMSLEVEL=2\n"
                              f"RTINSECONDS={head.get('RTINSECONDS', 0)}\n"
                              + "".join(f"{a:.4f} {b:.1f}\n" for a, b in p) + "END IONS\n\n")
        m = pd.DataFrame(rows, columns=["scan", "variant", "feature", "chimera_partner", "precursor_mz",
                                        "peaks_before", "peaks_after"])
        m.to_csv(HERE / f"scan_map_{mode}.tsv", sep="\t", index=False)
        print(mode, "spectra written:", n, "| without chimera partner:", sum(v is None for v in partners.values()))
        print(m.groupby("variant", sort=False)[["peaks_before", "peaks_after"]].median().to_string())


main()

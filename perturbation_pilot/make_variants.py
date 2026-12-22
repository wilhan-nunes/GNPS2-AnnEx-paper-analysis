"""Create the pre-specified spectral variants of each query.

Run: python -I make_variants.py
Writes data/variants.mgf (SCANS = query*100 + variant) and results/variants.tsv.
Expected outcomes are fixed here, before any search or scoring.
"""
import pickle
import random
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA, RESULTS, SEED

VARIANTS = [  # id, name, expected outcome
    ("unchanged", "baseline"),
    ("noise_50", "class holds if the annotation stays right"),
    ("noise_200", "class holds if the annotation stays right"),
    ("jitter_30", "class holds if the annotation stays right"),
    ("dropout_25", "lower class if the evidence weakens"),
    ("dropout_50", "lower class if the evidence weakens"),
    ("precursor_7ppm", "mass penalty applies"),
    ("precursor_20ppm", "mass penalty applies"),
    ("fragment_0.01Da", "lower scores or lost matches"),
    ("chimera_75_25", "class may drop"),
    ("chimera_50_50", "not consistent"),
    ("decoy", "no match, or not consistent"),
]


def unit(peaks):
    total = sum(i for _, i in peaks)
    return [(m, i / total) for m, i in peaks]


def mix(a, b, wa):
    peaks = sorted([(m, i * wa) for m, i in unit(a)] + [(m, i * (1 - wa)) for m, i in unit(b)])
    out = []
    for m, i in peaks:
        if out and m - out[-1][0] <= 0.01:
            m0, i0 = out[-1]
            out[-1] = ((m0 * i0 + m * i) / (i0 + i), i0 + i)
        else:
            out.append((m, i))
    return [(m, i * 1e6) for m, i in out]


def main():
    with open(DATA / "pools.pkl", "rb") as fh:
        pools = pickle.load(fh)
    manifest = []
    with open(DATA / "variants.mgf", "w") as mgf:
        for c in pools["chosen"]:
            pool = pools[c["arm"]]
            for v, (name, expected) in enumerate(VARIANTS):
                rng = random.Random(f"{SEED}-{c['query']}-{name}")
                peaks, mz, partner, note = list(c["peaks"]), c["precursor_mz"], "", ""
                base = max(i for _, i in peaks)
                if name.startswith("noise"):
                    n = round(len(peaks) * int(name.split("_")[1]) / 100)
                    peaks += [(rng.uniform(50, mz), rng.uniform(0, 0.10) * base) for _ in range(n)]
                elif name == "jitter_30":
                    peaks = [(m, i * rng.uniform(0.7, 1.3)) for m, i in peaks]
                elif name.startswith("dropout"):
                    keep = max(1, round(len(peaks) * (1 - int(name.split("_")[1]) / 100)))
                    peaks = rng.sample(peaks, keep)
                elif name.startswith("precursor"):
                    mz *= 1 + int(name.split("_")[1][:-3]) * 1e-6
                elif name.startswith("fragment"):
                    peaks = [(m + 0.01, i) for m, i in peaks]
                elif name.startswith("chimera"):
                    near = [o for o in pool if o["key"] != c["key"] and abs(o["precursor_mz"] - c["precursor_mz"]) <= 0.5]
                    # same partner at both ratios
                    pick = random.Random(f"{SEED}-{c['query']}-partner")
                    if not near:
                        note = "no co-isolatable partner"
                    else:
                        o = pick.choice(near)
                        partner = o["key"]
                        peaks = mix(peaks, o["peaks"], int(name.split("_")[1]) / 100)
                elif name == "decoy":
                    donors = [o for o in pool if o["key"] != c["key"] and abs(o["precursor_mz"] - mz) > 20
                              and sum(m < mz - 0.5 for m, _ in o["peaks"]) >= 6]
                    o = rng.choice(donors)
                    partner = o["key"]
                    peaks = [(m, i) for m, i in o["peaks"] if m < mz - 0.5]
                scan = c["query"] * 100 + v
                manifest.append(dict(scan=scan, query=c["query"], arm=c["arm"], group=c["group"], variant=name,
                                     expected=expected, truth_key="" if name == "decoy" else c["key"],
                                     partner_key=partner, precursor_mz=mz, n_peaks=len(peaks), note=note))
                if note:
                    continue
                mgf.write(f"BEGIN IONS\nSCANS={scan}\nPEPMASS={mz}\nCHARGE=1\n"
                          + "".join(f"{m:.6f} {i:.6f}\n" for m, i in sorted(peaks)) + "END IONS\n")
    m = pd.DataFrame(manifest)
    m.to_csv(RESULTS / "variants.tsv", sep="\t", index=False)
    print(m.groupby(["variant", "arm"]).size().unstack().to_string())
    print("skipped:", m[m.note != ""].groupby("variant").size().to_dict())


main()

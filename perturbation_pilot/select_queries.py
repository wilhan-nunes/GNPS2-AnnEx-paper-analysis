"""Build library metadata, then choose the pilot's query spectra.

Run: python -I select_queries.py --engine DIR
Writes data/target_meta.tsv.gz, data/queries.mgf and results/queries.tsv.
"""
import argparse
import pickle
import random
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DATA, HERE, LIBS, PROTON, RESULTS, SEED, SOURCES, TARGETS, clean, read_mgf, structure)

N_ISOMER, N_GENERAL, N_LOW, N_LIPID = 20, 15, 15, 20
ap = argparse.ArgumentParser()
ap.add_argument("--engine", required=True)
args = ap.parse_args()
RESULTS.mkdir(exist_ok=True)

# ---- metadata of every target spectrum -------------------------------------
rows = []
for lib in TARGETS:
    n = 0
    for head, _ in read_mgf(LIBS / f"{lib}.mgf", peaks=False):
        s = structure(clean(head.get("SMILES")), clean(head.get("INCHI")))
        rows.append((lib, head.get("SPECTRUMID", ""), clean(head.get("NAME")), clean(head.get("SMILES")),
                     clean(head.get("INCHI")), clean(head.get("INCHIAUX")), head.get("IONMODE", ""),
                     float(head.get("PEPMASS", "0").split()[0] or 0), *(s or ("", "", np.nan))))
        n += 1
    print(lib, n, flush=True)
meta = pd.DataFrame(rows, columns=["library", "spectrum_id", "name", "smiles", "inchi", "inchiaux", "ionmode",
                                   "pepmass", "key", "formula", "mass"])
meta.to_csv(DATA / "target_meta.tsv.gz", sep="\t", index=False)
cov = meta.groupby("library").agg(spectra=("key", "size"), with_structure=("key", lambda k: (k != "").mean()))
cov.to_csv(RESULTS / "target_libraries.tsv", sep="\t")
print(cov.round(3).to_string())

structured = meta[meta.key != ""].sort_values("pepmass")
t_mz = structured.pepmass.to_numpy()
t_key = structured.key.to_numpy()
t_formula = structured.formula.to_numpy()


def near(mz, tol=0.02):
    return slice(np.searchsorted(t_mz, mz - tol), np.searchsorted(t_mz, mz + tol, side="right"))


def candidates(source):
    """Positive [M+H]+ spectra with a structure that matches the precursor."""
    out = []
    for head, peaks in read_mgf(LIBS / f"{source}.mgf"):
        name = clean(head.get("NAME"))
        smiles = clean(head.get("SMILES"))
        s = structure(smiles, clean(head.get("INCHI")))
        mz = float(head.get("PEPMASS", "0").split()[0] or 0)
        if s is None or head.get("IONMODE", "").lower() != "positive" or len(peaks) < 3:
            continue
        # cations such as PC: the neutral formula already carries the charge
        ion = s[2] - 0.000549 if "+" in s[1] else s[2] + PROTON
        if abs(mz - ion) > 0.01:
            continue
        base = max(i for _, i in peaks)
        frags = sum(1 for m, i in peaks if i >= 0.01 * base and abs(m - mz) > 0.5)
        out.append(dict(source=source, spectrum_id=head.get("SPECTRUMID", ""), name=name, smiles=smiles,
                        key=s[0], formula=s[1], precursor_mz=mz, n_fragments=frags, peaks=peaks))
    return out


def write_mgf(path, items):
    with open(path, "w") as fh:
        for scan, c in items:
            fh.write(f"BEGIN IONS\nSCANS={scan}\nPEPMASS={c['precursor_mz']}\nCHARGE=1\n"
                     + "".join(f"{m} {i}\n" for m, i in c["peaks"]) + "END IONS\n")


rng = random.Random(SEED)
standards = pd.read_csv(HERE.parent / "MSMLS_lib/data/ground_truth/MSMLS_Standards.tsv", sep="\t")
excluded = {structure(s)[0] for s in standards.SMILES}
lipid_pool = candidates(SOURCES["lipid"])
lipid_keys = {c["key"] for c in lipid_pool}

# ---- main arm ---------------------------------------------------------------
main_pool = candidates(SOURCES["main"])
by_key = defaultdict(list)
for c in main_pool:
    w = near(c["precursor_mz"])
    if c["key"] not in excluded and c["key"] not in lipid_keys and (t_key[w] == c["key"]).any():
        c["has_isomer"] = bool(((t_key[w] != c["key"]) & (t_formula[w] == c["formula"])).any())
        by_key[c["key"]].append(c)
keys = sorted(by_key)
rng.shuffle(keys)
chosen, used = [], set()
rules = [("few fragments", N_LOW, lambda c: 3 <= c["n_fragments"] <= 6),
         ("isomers", N_ISOMER, lambda c: c["n_fragments"] > 6 and c["has_isomer"]),
         ("general", N_GENERAL, lambda c: c["n_fragments"] > 6)]
for group, n, rule in rules:
    pool = [k for k in keys if k not in used and any(map(rule, by_key[k]))]
    print(f"{group}: {len(pool)} eligible compounds")
    assert len(pool) >= n, group
    for k in pool[:n]:
        used.add(k)
        c = rng.choice([c for c in by_key[k] if rule(c)])
        chosen.append(dict(c, arm="main", group=group))

# ---- lipid arm: keep only queries that get at least one hit -----------------
by_key = defaultdict(list)
for c in lipid_pool:
    by_key[c["key"] + "|" + c["name"]].append(c)
pool = [(i, rng.choice(by_key[k])) for i, k in enumerate(sorted(by_key))]
write_mgf(DATA / "lipid_candidates.mgf", pool)
subprocess.run(["node", str(HERE / "search.mjs"), "--engine", args.engine, "--query",
                str(DATA / "lipid_candidates.mgf"), "--out", str(DATA / "lipid_candidate_hits.tsv")]
               + [str(LIBS / f"{x}.mgf") for x in TARGETS], check=True)
hits = pd.read_csv(DATA / "lipid_candidate_hits.tsv", sep="\t")
with_hit = set(hits.query_scan)
usable = [c for i, c in pool if i in with_hit]
print(f"lipids: {len(pool)} candidates, {len(usable)} with at least one hit")
(RESULTS / "lipid_feasibility.txt").write_text(
    f"candidate lipid queries: {len(pool)}\nwith at least one hit (cosine >= 0.7, >= 3 peaks): {len(usable)}\n")
if len(usable) >= N_LIPID:
    rng.shuffle(usable)
    chosen += [dict(c, arm="lipid", group="lipid") for c in usable[:N_LIPID]]
else:
    print("fewer than 20 usable lipid queries: lipid arm not selected")

for i, c in enumerate(chosen, 1):
    c["query"] = i
# source pools and chosen queries, used to build the spectral variants
with open(DATA / "pools.pkl", "wb") as fh:
    pickle.dump({"main": main_pool, "lipid": lipid_pool, "chosen": chosen}, fh)
write_mgf(DATA / "queries.mgf", [(c["query"], c) for c in chosen])
cols = ["query", "arm", "group", "source", "spectrum_id", "name", "key", "formula", "precursor_mz", "n_fragments",
        "smiles"]
pd.DataFrame(chosen)[cols].to_csv(RESULTS / "queries.tsv", sep="\t", index=False)
print(pd.DataFrame(chosen).group.value_counts().to_string())

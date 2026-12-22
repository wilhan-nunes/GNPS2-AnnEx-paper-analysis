"""Check the local engine against the GNPS2 standards task (fe83e1b8...).

Run: python -I parity.py --engine DIR --query-mgf TASK_SPECTRA.mgf
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA, HERE, LIBS, RESULTS, SOURCES, TARGETS, read_mgf

ap = argparse.ArgumentParser()
ap.add_argument("--engine", required=True)
ap.add_argument("--query-mgf", required=True)
a = ap.parse_args()
gnps = pd.read_csv(DATA / "standards_gnps2_hits.tsv", sep="\t")
scans = set(gnps["#Scan#"].astype(str))
q = DATA / "parity_queries.mgf"
n = 0
with open(q, "w") as out:
    for head, peaks in read_mgf(a.query_mgf):
        if head.get("SCANS") in scans:
            n += 1
            out.write("BEGIN IONS\n" + "".join(f"{k}={v}\n" for k, v in head.items())
                      + "".join(f"{m} {i}\n" for m, i in peaks) + "END IONS\n")
libs = [SOURCES["main"]] + TARGETS
print("query spectra:", n)
subprocess.run(["node", str(HERE / "search.mjs"), "--engine", a.engine, "--query", str(q), "--out",
                str(DATA / "parity_hits.tsv")] + [str(LIBS / f"{x}.mgf") for x in libs], check=True)
loc = pd.read_csv(DATA / "parity_hits.tsv", sep="\t")
for d, sc, lib in ((loc, "query_scan", "library_file"), (gnps, "#Scan#", "LibraryName")):
    d["scan"] = d[sc].astype(str)
    d["lib"] = d[lib].str.replace(".mgf", "", regex=False)
loc = loc.rename(columns={"spectrum_id": "sid", "cosine": "cos_local", "matched_peaks": "peaks_local"})
gnps = gnps.rename(columns={"SpectrumID": "sid", "MQScore": "cos_gnps", "SharedPeaks": "peaks_gnps"})
g = gnps[gnps.lib.isin(libs)]
m = g.merge(loc, on=["scan", "sid", "lib"], how="left")
found = m.cos_local.notna()
diff = (m.cos_local - m.cos_gnps).abs()[found]
lines = [f"GNPS2 hits: {len(gnps)}; in downloaded libraries: {len(g)} ({100 * len(g) / len(gnps):.1f}%)",
         f"reproduced locally (same scan, library, spectrum): {found.sum()} ({100 * found.mean():.1f}%)",
         f"cosine difference: median {diff.median():.5f}, 95th pct {diff.quantile(.95):.5f}, "
         f"within 0.001: {100 * (diff <= 0.001).mean():.1f}%, within 0.01: {100 * (diff <= 0.01).mean():.1f}%",
         f"same matched-peak count: {100 * (m.peaks_local == m.peaks_gnps)[found].mean():.1f}%"]
# local hits that GNPS2 should have listed: above the scan's 10th-best GNPS2 cosine
floor = gnps.groupby("scan").agg(n=("sid", "size"), low=("cos_gnps", "min"))
x = loc.merge(floor, on="scan").merge(g[["scan", "sid", "lib", "cos_gnps"]], on=["scan", "sid", "lib"], how="left")
extra = x[x.cos_gnps.isna() & (((x.n >= 10) & (x.cos_local > x.low + 0.001)) | (x.n < 10))]
lines.append(f"local hits that GNPS2 did not list although they outrank its cut-off: {len(extra)}")
lines.append("missing by library:\n" + m[~found].lib.value_counts().to_string())
lines.append("extra by library:\n" + extra.lib.value_counts().to_string())
(RESULTS / "parity.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

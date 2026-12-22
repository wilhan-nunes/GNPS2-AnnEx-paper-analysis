"""Download the two Everything Bagel searches (min cosine 0.5, top k 1000) and keep the top 10 hits per spectrum.

Taking the top 10 at 0.5 and then filtering by cosine gives the same rows as the top 10 above 0.6 or 0.7.
"""
import hashlib
import subprocess
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent.parent / "data/task"
TASKS = {"neg": "5fc2de9aabfb4d4cba3827e67500e38e", "pos": "12b61864b00c4915bea3db6734d9a905"}

for mode, task in TASKS.items():
    raw = DATA / f"perturbed_{mode}_raw.tsv"
    url = (f"https://gnps2.org/resultfile?task={task}&file="
           "nf_output/library_search/merged_library_search_results.tsv")
    subprocess.run(["curl", "-sSf", "--max-time", "900", "-o", str(raw), url], check=True)
    sha = hashlib.sha256(raw.read_bytes()).hexdigest()
    h = pd.read_csv(raw, sep="\t", dtype=str, keep_default_na=False, index_col=False)
    h["_c"], h["_p"] = h.cosine.astype(float), pd.to_numeric(h.matched_peaks, errors="coerce")
    top = (h.sort_values(["query_scan", "_c", "_p"], ascending=[True, False, False], kind="stable")
           .groupby("query_scan", sort=False).head(10))
    n = h.groupby("query_scan").size()
    top.drop(columns=["_c", "_p"]).to_csv(DATA / f"perturbed_{mode}_top10.tsv", sep="\t", index=False)
    print(mode, task, "raw sha256", sha)
    print("  rows", len(h), "| spectra with a hit", len(n), "| max hits per spectrum", n.max(),
          "| kept", len(top), "| min cosine", h._c.min())
    print("  columns", list(h.columns)[:14])
    raw.unlink()

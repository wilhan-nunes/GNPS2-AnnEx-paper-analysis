"""Download the decoy Everything Bagel search (min cosine 0.5, top k 1000); keep the top 10 hits per spectrum."""
import hashlib, subprocess
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
TASK = "0c9fa0c2c7b941068ccfeeb8566b3d36"
raw = HERE / "decoy_raw.tsv"
url = f"https://gnps2.org/resultfile?task={TASK}&file=nf_output/library_search/merged_library_search_results.tsv"
subprocess.run(["curl", "-sSf", "--max-time", "900", "-o", str(raw), url], check=True)
print("raw sha256", hashlib.sha256(raw.read_bytes()).hexdigest())
h = pd.read_csv(raw, sep="\t", dtype=str, keep_default_na=False, index_col=False)
h["_c"], h["_p"] = h.cosine.astype(float), pd.to_numeric(h.matched_peaks, errors="coerce")
top = (h.sort_values(["query_scan", "_c", "_p"], ascending=[True, False, False], kind="stable").groupby("query_scan", sort=False).head(10))
n = h.groupby("query_scan").size()
top.drop(columns=["_c", "_p"]).to_csv(HERE / "decoy_top10.tsv", sep="\t", index=False)
print("rows", len(h), "| decoys with a hit", len(n), "of 4680 | max hits per decoy", n.max(), "| kept", len(top), "| min cosine", h._c.min())
for t in (0.5, 0.6, 0.7):
    print(f"  decoys with a hit at cosine >= {t}:", h[h._c >= t].query_scan.nunique())
print("columns", list(h.columns))
raw.unlink()

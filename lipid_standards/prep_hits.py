"""Prepare the hits for the assigned features: drop GNPS-EMBL-MCF (source of the standards), keep the top 10 at cosine >= 0.7.

Main: all libraries except EMBL-MCF. Variant: also without GNPS-LIPID-MAPS-STANDARDS-SPECTRA-DB. Run: python -I -B prep_hits.py
"""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
EMBL, LIPIDMAPS = "GNPS-EMBL-MCF.mgf", "GNPS-LIPID-MAPS-STANDARDS-SPECTRA-DB.mgf"
out = []
for mode in ("pos", "neg"):
    raw = pd.read_csv(HERE / mode / "library_raw.tsv", sep="\t", dtype=str, keep_default_na=False, index_col=False)
    raw["cosine_f"] = raw.cosine.astype(float)
    raw["peaks_f"] = pd.to_numeric(raw.matched_peaks, errors="coerce")
    assigned = set(pd.read_csv(HERE / f"assignment_{mode}.csv").feature.astype(str))
    h = raw[raw.query_scan.isin(assigned)]
    out.append(f"{mode}: raw rows {len(raw)}; rows for assigned features {len(h)}; spectra at the 1000 cap {int((h.groupby('query_scan').size() >= 1000).sum())}; EMBL-MCF rows {int((h.library_filename == EMBL).sum())}")
    for name, drop, cut in (("main", {EMBL}, 0.7), ("variant", {EMBL, LIPIDMAPS}, 0.7), ("c0.6", {EMBL}, 0.6), ("c0.5", {EMBL}, 0.5)):  # c0.6 and c0.5: exploratory, added after the main results
        g = h[~h.library_filename.isin(drop) & (h.cosine_f >= cut)]
        g = g.sort_values(["query_scan", "cosine_f", "peaks_f"], ascending=[True, False, False], kind="stable").groupby("query_scan").head(10)
        g.drop(columns=["cosine_f", "peaks_f"]).to_csv(HERE / mode / f"hits_{name}.tsv", sep="\t", index=False)
        has = (g.SMILES.str.len() > 3) & ~g.SMILES.isin(["N/A", "nan"]) | g.INCHI.str.startswith("InChI")
        out.append(f"  {name}: hits {len(g)} for {g.query_scan.nunique()} of {len(assigned)} assigned features; with a structure {100 * has.mean():.1f}%")
        by = g.assign(has=has).groupby("library_filename").agg(hits=("has", "size"), with_structure=("has", "mean")).sort_values("hits", ascending=False)
        by["with_structure"] = (100 * by.with_structure).round(0)
        out.append("    top libraries (hits, % with structure): " + "; ".join(f"{k} {int(r.hits)}, {int(r.with_structure)}%" for k, r in by.head(8).iterrows()))
(HERE / "hits_summary.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))

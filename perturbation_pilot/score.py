"""Score every variant with the GNPS2-AnnEx web app (headless browser).

Run: python -I score.py --app-repo /path/to/NextGenWebApps
Input data/variant_hits.tsv (search.mjs). Each variant is scored as its own
table, as one job would be, plus a "correct compound removed" table made from
the unchanged hits. Writes results/scores.tsv and data/hits_top10.tsv.gz.
"""
import argparse
import glob
import logging
import os
import re
import sys
import threading
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA, RESULTS

ap = argparse.ArgumentParser()
ap.add_argument("--app-repo", required=True)
repo = Path(ap.parse_args().app_repo).resolve()

hits = pd.read_csv(DATA / "variant_hits.tsv", sep="\t", dtype={"spectrum_id": str})
hits["library"] = hits.library_file.str.replace(".mgf", "", regex=False)
meta = pd.read_csv(DATA / "target_meta.tsv.gz", sep="\t", keep_default_na=False,
                   dtype={"spectrum_id": str}).drop_duplicates(["library", "spectrum_id"])
hits = hits.merge(meta, on=["library", "spectrum_id"], how="left", validate="many_to_one")
assert hits.name.notna().all(), "hit without library metadata"
variants = pd.read_csv(RESULTS / "variants.tsv", sep="\t", keep_default_na=False)
queries = pd.read_csv(RESULTS / "queries.tsv", sep="\t", keep_default_na=False)
hits = hits.merge(variants[["scan", "query", "variant", "precursor_mz"]], left_on="query_scan", right_on="scan")
hits["ppm"] = (hits.precursor_mz - hits.library_precursor_mz).abs() / hits.library_precursor_mz * 1e6
hits = hits.sort_values(["scan", "cosine", "matched_peaks", "library", "spectrum_id"],
                        ascending=[True, False, False, True, True])


def plain(name):
    name = re.sub(r"\s*(collisionenergy:\S+|-\s*[\d.]+\s*ev|\[?m\+h\]?\+?)", "", str(name).lower())
    return re.sub(r"[^a-z0-9]", "", name)


# correct compound removed: drop hits with the right structure, and unstructured hits carrying its name
base = hits[hits.variant == "unchanged"].copy()
q = queries.set_index("query")
keep = []
for query, g in base.groupby("query"):
    right = g.key == q.at[query, "key"]
    names = set(g.loc[right, "name"].map(plain)) | {plain(q.at[query, "name"])}
    keep.append(g[~right & ~((g.key == "") & g["name"].map(plain).isin(names))])
removed = pd.concat(keep).assign(variant="correct_removed")
table = pd.concat([hits, removed]).groupby(["variant", "scan"], sort=False).head(10).reset_index(drop=True)
table.to_csv(DATA / "hits_top10.tsv.gz", sep="\t", index=False)


def rows(g):
    return [{"#Scan#": str(r.scan), "Compound_Name": r["name"], "MQScore": str(r.cosine),
             "SharedPeaks": str(r.matched_peaks), "Smiles": r.smiles, "INCHI": r.inchi, "INCHI_AUX": r.inchiaux,
             "LibraryName": r.library_file, "MZErrorPPM": f"{r.ppm:.5f}", "SpecMZ": str(r.precursor_mz),
             "SpectrumID": r.spectrum_id} for _, r in g.iterrows()]


JS = """async ([rows, mgf]) => {
  if (!RDKitMod) await loadRDKit();
  var normalized = normalizeLibraryMatchesTable(rows);
  if (normalized.some(function (r) { return !isValidField(r.Smiles) && isValidField(r.INCHI); }))
    await deriveSmilesFromInchi(normalized, function () {});
  var index = parseMgf(mgf);
  function run(gauss) { return computeScanLevelConfidence(normalized, {taskId: "local", workflowChoice: "local",
      mgfIndex: index, ppmGateMode: !gauss}); }
  var other = {};
  run(true).forEach(function (r) { other[r.scan] = [r.confidence_score, r.confidence_label]; });
  return run(false).map(function (r) {
    var g = r._groups.filter(function (x) { return x.support_group_key === r.support_group_key; })[0] || {};
    return {scan: +r.scan, structure_key: r.structure_key, top_compound: r.top_compound, score: r.confidence_score,
      label: r.confidence_label, supporting: r.supporting_matches, total: r.total_matches,
      max_cosine: r.max_cosine, median_ppm: r.median_abs_ppm_error, mz_precision: r.mz_precision,
      winner_smiles: g.smiles || "", winner_name: g.compound || "",
      score_gaussian: other[r.scan][0], label_gaussian: other[r.scan][1]};
  });
}"""


def main():
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    sys.path.insert(0, str(repo))
    sys.dont_write_bytecode = True
    from app import app
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    mgf = (DATA / "variants.mgf").read_text()
    # the removed-compound table reuses the unchanged spectra
    out = []
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            page = browser.new_page()
            errors = []
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
            for variant, g in table.groupby("variant", sort=False):
                res = page.evaluate(JS, [rows(g), mgf])
                out += [dict(r, variant=variant) for r in res]
                print(variant, len(res), flush=True)
            assert not errors, errors
            browser.close()
    finally:
        server.shutdown()
    pd.DataFrame(out).to_csv(RESULTS / "scores.tsv", sep="\t", index=False)


main()

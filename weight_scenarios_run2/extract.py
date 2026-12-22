"""Get support groups, WCRS values and query peak counts from the app. No outside requests.

Run from this folder: python -I -B extract.py --app-repo /path/to/NextGenWebApps
Writes results/hit_groups.tsv and results/group_wcrs.tsv.
"""
import argparse
import glob
import json
import logging
import os
import sys
import threading
import urllib.parse
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "perturbation_pilot"
ap = argparse.ArgumentParser()
ap.add_argument("--app-repo", required=True)
repo = Path(ap.parse_args().app_repo).resolve()

table = pd.read_csv(PILOT / "data/hits_top10.tsv.gz", sep="\t", keep_default_na=False, dtype={"spectrum_id": str})
table["hit"] = range(len(table))
mgf = (PILOT / "data/variants.mgf").read_text()


def rows(g):
    return [{"#Scan#": str(r.scan), "Compound_Name": r["name"], "MQScore": str(r.cosine),
             "SharedPeaks": str(r.matched_peaks), "Smiles": r.smiles, "INCHI": r.inchi, "INCHI_AUX": r.inchiaux,
             "LibraryName": r.library_file, "MZErrorPPM": f"{r.ppm:.5f}", "SpecMZ": str(r.precursor_mz),
             "SpectrumID": r.spectrum_id, "HitId": str(r.hit)} for _, r in g.iterrows()]


# same preparation as the app's scorer, calling the app's own functions
JS = """async ([rows, mgf]) => {
  if (!RDKitMod) await loadRDKit();
  var normalized = normalizeLibraryMatchesTable(rows);
  if (normalized.some(function (r) { return !isValidField(r.Smiles) && isValidField(r.INCHI); }))
    await deriveSmilesFromInchi(normalized, function () {});
  var index = parseMgf(mgf);
  var work = normalized.map(function (r) {
    var o = Object.assign({}, r);
    o._cosine = toNum(o.MQScore, 0.0);
    o._structure_key = canonicalStructureKey(o);
    o._compound = cleanCompoundName(String(o.Compound_Name));
    o._smiles = toText(o.Smiles); o._inchikey = toText(o.InChIKey || ""); o._inchi = toText(o.INCHI);
    return o;
  });
  work = annotateSupportGroups(work);
  var hits = work.map(function (r) { return {hit: +r.HitId, group: r._support_group_key, app_key: r._structure_key,
      smiles_used: r._smiles}; });
  var groups = [];
  var byScan = groupBy(work, function (r) { return r["#Scan#"]; });
  byScan.order.forEach(function (scan) {
    var byGroup = groupBy(byScan.map[scan], function (r) { return r._support_group_key; });
    var reps = {}, sizes = [];
    byGroup.order.forEach(function (k) {
      var g = byGroup.map[k];
      var top = g.slice().sort(function (a, b) { return b._cosine - a._cosine; })[0];
      var raw = toText(top.Smiles);
      reps[k] = raw && ["nan", "none"].indexOf(raw.toLowerCase()) === -1 ? (canonicalSmiles(raw) || raw) : null;
      sizes.push({id: k, size: g.length});
    });
    var any = Object.keys(reps).some(function (k) { return reps[k] !== null; });
    var res = sizes.length >= 2 && any ? wcrs(sizes, computeCrossGroupTanimoto(reps), 1.0) : null;
    var peaks = filteredPeakCount(index, scan);
    sizes.forEach(function (s) {
      var w = res ? res.results.filter(function (x) { return x.id === s.id; })[0] : null;
      groups.push({scan: +scan, group: s.id, wcrs_similarity: w ? w.avg_similarity : null,
                   wcrs_winner: res ? res.winner === s.id : null, any_smiles: any, query_peaks: peaks});
    });
  });
  var summary = computeScanLevelConfidence(normalized, {taskId: "local", workflowChoice: "local", mgfIndex: index});
  return {hits: hits, groups: groups, scores: summary.map(function (r) { return {scan: +r.scan,
      support_group: r.support_group_key, score: r.confidence_score, label: r.confidence_label,
      tanimoto: r.tanimoto_score, source: r.tanimoto_source}; })};
}"""


def pubchem(route):
    body = route.request.post_data or ""
    inchi = urllib.parse.parse_qs(body).get("inchi", [""])[0]
    if not inchi:
        inchi = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query).get("inchi", [""])[0]
    mol = Chem.MolFromInchi(inchi) if inchi else None
    if mol is None:
        return route.fulfill(status=404, body="{}", headers={"Access-Control-Allow-Origin": "*"})
    smi = Chem.MolToSmiles(mol)
    route.fulfill(status=200, content_type="application/json", headers={"Access-Control-Allow-Origin": "*"},
                  body=json.dumps({"PropertyTable": {"Properties": [{"IsomericSMILES": smi, "SMILES": smi}]}}))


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
    out = {"hits": [], "groups": [], "scores": []}
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            page = browser.new_page()
            page.route("**/*", lambda r: r.continue_() if r.request.url.startswith(
                (f"http://127.0.0.1:{server.server_port}/", "https://cdn.jsdelivr.net/npm/@rdkit/")) else r.abort())
            page.route("**/pubchem.ncbi.nlm.nih.gov/**", pubchem)
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
            for variant, g in table.groupby("variant", sort=False):
                res = page.evaluate(JS, [rows(g), mgf])
                for k in out:
                    out[k] += [dict(r, variant=variant) for r in res[k]]
            browser.close()
    finally:
        server.shutdown()
    hits = table.merge(pd.DataFrame(out["hits"]).drop(columns="variant"), on="hit", validate="one_to_one")
    hits.to_csv(HERE / "results/hit_groups.tsv", sep="\t", index=False)
    pd.DataFrame(out["groups"]).to_csv(HERE / "results/group_wcrs.tsv", sep="\t", index=False)
    pd.DataFrame(out["scores"]).to_csv(HERE / "results/app_scores.tsv", sep="\t", index=False)
    print(len(hits), "hits,", len(out["scores"]), "cases")


main()

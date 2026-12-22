"""Re-score the primary and stress cases, keeping score components. No outside requests.

Run from this folder: python -I -B rescore.py --app-repo /path/to/NextGenWebApps
Stops if scores or classes differ from the pilot.
"""
import argparse
import json
import sys
import urllib.parse
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "perturbation_pilot"
sys.path.insert(0, str(PILOT))
ap = argparse.ArgumentParser()
ap.add_argument("--app-repo", required=True)
repo = Path(ap.parse_args().app_repo).resolve()
src = (PILOT / "score.py").read_text()
# reuse the pilot's row builder and table preparation, then add the component fields
src = src.replace('winner_smiles: g.smiles || "", winner_name: g.compound || "",',
                  'winner_smiles: g.smiles || "", winner_name: g.compound || "", support_fraction: r.support_fraction,'
                  ' tanimoto_score: r.tanimoto_score, cosine_consistency: r.cosine_consistency,'
                  ' shared_peaks_score: r.shared_peaks_score, library_diversity_score: r.library_diversity_score,'
                  ' tanimoto_source: r.tanimoto_source,')
start = src.index('JS = """') + len('JS = """')
JS = src[start:src.index('"""', start)]
ns = {}
exec(src[src.index("def rows(g):"):src.index('JS = """')], ns)

table = pd.read_csv(PILOT / "data/hits_top10.tsv.gz", sep="\t", keep_default_na=False, dtype={"spectrum_id": str})
mgf = (PILOT / "data/variants.mgf").read_text()
asked = []


def pubchem(route):
    body = route.request.post_data or ""
    inchi = urllib.parse.parse_qs(body).get("inchi", [""])[0]
    if not inchi:
        inchi = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query).get("inchi", [""])[0]
    mol = Chem.MolFromInchi(inchi) if inchi else None
    asked.append(bool(mol))
    if mol is None:
        return route.fulfill(status=404, body="{}", headers={"Access-Control-Allow-Origin": "*"})
    smi = Chem.MolToSmiles(mol)
    route.fulfill(status=200, content_type="application/json", headers={"Access-Control-Allow-Origin": "*"},
                  body=json.dumps({"PropertyTable": {"Properties": [{"IsomericSMILES": smi, "SMILES": smi}]}}))


def main():
    import glob, logging, os, threading
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    sys.path.insert(0, str(repo))
    sys.dont_write_bytecode = True
    from app import app
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    out = []
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            page = browser.new_page()
            # only the local app and the pinned RDKit.js files may be requested
            page.route("**/*", lambda r: r.continue_() if r.request.url.startswith(
                (f"http://127.0.0.1:{server.server_port}/", "https://cdn.jsdelivr.net/npm/@rdkit/")) else r.abort())
            page.route("**/pubchem.ncbi.nlm.nih.gov/**", pubchem)
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
            for variant, g in table.groupby("variant", sort=False):
                out += [dict(r, variant=variant) for r in page.evaluate(JS, [ns["rows"](g), mgf])]
            browser.close()
    finally:
        server.shutdown()
    new = pd.DataFrame(out)
    new.to_csv(HERE / "results/scores_components.tsv", sep="\t", index=False)
    old = pd.read_csv(PILOT / "results/scores.tsv", sep="\t", keep_default_na=False)
    m = old.merge(new, on=["variant", "scan"], suffixes=("_old", "_new"), how="outer", indicator=True)
    bad = m[(m._merge != "both") | ((m.score_old - m.score_new).abs() > 0.05) | (m.label_old != m.label_new)
            | (m.structure_key_old.fillna("") != m.structure_key_new.fillna(""))]
    print(f"cases: pilot {len(old)}, now {len(new)}; differing {len(bad)}; local InChI answers {len(asked)}")
    if len(bad):
        print(bad[["variant", "scan", "score_old", "score_new", "label_old", "label_new"]].to_string(index=False))
        raise SystemExit("STOP: pilot results not reproduced")


main()

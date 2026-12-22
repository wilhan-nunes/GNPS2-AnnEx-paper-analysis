"""Score the two glucuronide Everything Bagel tasks with the web app and keep their library hits.

Run: python -I -B export_app_scores.py --app-repo /path/to/NextGenWebApps
Needs network access to gnps2.org and jsdelivr. Writes ../data/<mode>_scores.csv and <mode>_hits.csv.
"""
import argparse, glob, hashlib, logging, os, sys, threading
from pathlib import Path

import pandas as pd

TASKS = {"pos": "d34979ef785140178bed1a68109fb9d8", "neg": "a73f053fefc44b64a99e4c9740f318c4"}
DATA = Path(__file__).resolve().parent.parent / "data"
JS = """() => ({
  scores: currentSummary.map(function (r) { var o = Object.assign({}, r); delete o._groups; delete o.repeated_in_scans; return o; }),
  hits: lastInputs.normalized,
  status: document.getElementById('status').textContent,
  rdkit: RDKitMod.version()
})"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app-repo", required=True)
    repo = Path(ap.parse_args().app_repo).resolve()
    sys.path.insert(0, str(repo))
    sys.dont_write_bytecode = True
    from app import app
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    info = ["app sha256: " + hashlib.sha256((repo / "templates/gnps2_annex.html").read_bytes()).hexdigest(),
            "exported: " + str(pd.Timestamp.today().date())]
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            page = browser.new_page()
            page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
            for mode, task in TASKS.items():
                page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex?task={task}&workflow=eb")
                page.wait_for_function("() => /^(Scored|Error)/.test(document.getElementById('status').textContent)",
                                       timeout=500000)
                r = page.evaluate(JS)
                assert r["status"].startswith("Scored"), r["status"]
                pd.DataFrame(r["scores"]).to_csv(DATA / f"{mode}_scores.csv", index=False)
                pd.DataFrame(r["hits"]).to_csv(DATA / f"{mode}_hits.csv", index=False)
                info.append(f"{mode}: task {task}; {r['status']}; RDKit.js {r['rdkit']}")
            browser.close()
    finally:
        server.shutdown()
    (DATA / "export_info.txt").write_text("\n".join(info) + "\n")
    print("\n".join(info))


main()

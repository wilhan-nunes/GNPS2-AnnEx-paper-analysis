"""Export per-feature results from the GNPS2-AnnEx web app (headless browser).

Run: python export_app_scores.py --app-repo /path/to/NextGenWebApps
Needs flask, playwright + Chromium, and network access to gnps2.org and jsdelivr.
Writes data/<name>_scores.csv (default step penalty) and
data/<name>_scores_gaussian.csv (the app's own Gaussian mode, used as a check),
plus data/export_info.txt with the app file checksum.
"""
import argparse, glob, hashlib, os, sys, threading
from pathlib import Path

import pandas as pd

TASKS = {"standards": "fe83e1b8c6a0494f85eaf6933f6d4bdf",
         "plusrise": "b22ff1bc41624e29a28cf6e12fe17ad5"}
DATA = Path(__file__).resolve().parent / "data"
JS = """(gauss) => {
  var i = lastInputs;
  var rows = gauss ? computeScanLevelConfidence(i.normalized, {taskId: i.taskId, workflowChoice: i.workflowChoice,
      mgfIndex: i.mgfIndex, retentionTimes: i.retentionTimes, ppmGateMode: false}) : currentSummary;
  return rows.map(function (r) { var o = Object.assign({}, r); delete o._groups; delete o.repeated_in_scans; return o; });
}"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app-repo", required=True)
    repo = Path(ap.parse_args().app_repo).resolve()
    sys.path.insert(0, str(repo))
    sys.dont_write_bytecode = True
    from app import app
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    import logging
    logging.getLogger("werkzeug").setLevel(50)
    DATA.mkdir(exist_ok=True)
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
            for name, task in TASKS.items():
                page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex?task={task}&workflow=fbmn")
                page.wait_for_function("() => /^(Scored|Error)/.test(document.getElementById('status').textContent)",
                                       timeout=400000)
                status = page.locator("#status").inner_text()
                assert status.startswith("Scored"), status
                for gauss, suffix in ((False, ""), (True, "_gaussian")):
                    pd.DataFrame(page.evaluate(JS, gauss)).to_csv(DATA / f"{name}_scores{suffix}.csv", index=False)
                info.append(f"{name}: task {task}; {status}; RDKit.js {page.evaluate('() => RDKitMod.version()')}")
            browser.close()
    finally:
        server.shutdown()
    (DATA / "export_info.txt").write_text("\n".join(info) + "\n")
    print("\n".join(info))


if __name__ == "__main__":
    main()

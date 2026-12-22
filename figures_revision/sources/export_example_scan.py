"""Export the library hits and score components of the worked example (PlusRise scan 641) from the web app.

Run: python -I -B export_example_scan.py --app-repo /path/to/NextGenWebApps
Needs network access to gnps2.org and jsdelivr. Writes example_scan641.json next to this script.
"""
import argparse, glob, json, logging, os, sys, threading
from pathlib import Path

TASK, SCAN = "b22ff1bc41624e29a28cf6e12fe17ad5", "641"
JS = """(scan) => {
  var rows = lastInputs.normalized.filter(function (r) { return String(r["#Scan#"] || r.scan || r.Scan) === scan; });
  var s = currentSummary.filter(function (r) { return String(r.scan) === scan; })[0];
  return {hits: rows, summary: s, weights: DEFAULT_SCORE_WEIGHTS};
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
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            page = browser.new_page()
            page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex?task={TASK}&workflow=fbmn")
            page.wait_for_function("() => /^(Scored|Error)/.test(document.getElementById('status').textContent)",
                                   timeout=400000)
            assert page.locator("#status").inner_text().startswith("Scored")
            data = page.evaluate(JS, SCAN)
            browser.close()
    finally:
        server.shutdown()
    (Path(__file__).parent / "example_scan641.json").write_text(json.dumps(data, indent=1))
    s = data["summary"]
    print(len(data["hits"]), s["confidence_score"], s["confidence_label"], s["shared_peaks"], s["tanimoto_score"])
    for h in sorted(data["hits"], key=lambda h: -float(h["MQScore"])):
        print(h.get("Compound_Name", "")[:30], h["MQScore"], h.get("SharedPeaks"), h.get("MZErrorPPM"),
              h.get("LibraryName"), h.get("Smiles", "")[:60])
    print([g["compound"] + f' x{g["count"]}' for g in s["_groups"]])


main()

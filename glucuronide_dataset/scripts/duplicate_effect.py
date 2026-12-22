"""How much do duplicated multiplex-library entries change the positive-mode scores? (app functions, no app edit)

Run: python -I -B duplicate_effect.py --app-repo /path/to/NextGenWebApps
Writes ../data/pos_duplicate_effect.csv.
"""
import argparse, glob, logging, os, sys, threading
from pathlib import Path

import pandas as pd

TASK = "d34979ef785140178bed1a68109fb9d8"
JS = """() => {
  var i = lastInputs;
  function mux(r) { return String(r.LibraryName).indexOf("MULTIPLEX-SYNTHESIS") === 0; }
  function oneName(r) { var o = Object.assign({}, r); if (mux(o)) o.LibraryName = "MULTIPLEX-SYNTHESIS.mgf"; return o; }
  var seen = {};
  var dedup = i.normalized.filter(function (r) {
    if (!mux(r)) return true;
    var k = [r["#Scan#"], r.Compound_Name, r.Smiles, Number(r.MQScore).toFixed(5), r.SharedPeaks].join("|");
    if (seen[k]) return false; seen[k] = true; return true;
  });
  function run(rows) {
    return computeScanLevelConfidence(rows, {taskId: i.taskId, workflowChoice: i.workflowChoice, mgfIndex: i.mgfIndex})
      .map(function (r) { return {scan: r.scan, score: r.confidence_score, label: r.confidence_label, key: r.structure_key}; });
  }
  return {current: run(i.normalized), one_library: run(i.normalized.map(oneName)), deduplicated: run(dedup.map(oneName)),
          rows: [i.normalized.length, dedup.length]};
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
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex?task={TASK}&workflow=eb")
            page.wait_for_function("() => /^(Scored|Error)/.test(document.getElementById('status').textContent)",
                                   timeout=500000)
            r = page.evaluate(JS)
            browser.close()
    finally:
        server.shutdown()
    d = None
    for name in ("current", "one_library", "deduplicated"):
        t = pd.DataFrame(r[name]).add_suffix("_" + name).rename(columns={"scan_" + name: "scan"})
        d = t if d is None else d.merge(t, on="scan")
    d.to_csv(Path(__file__).resolve().parent.parent / "data/pos_duplicate_effect.csv", index=False)
    print("rows", r["rows"], "features", len(d))
    for name in ("current", "one_library", "deduplicated"):
        print(name, d["label_" + name].value_counts().to_dict(),
              "label changed", int((d["label_" + name] != d.label_current).sum()),
              "structure changed", int((d["key_" + name] != d.key_current).sum()))


main()

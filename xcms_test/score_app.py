"""Load the XCMS export into the web application through its local-file upload and save the score table.
Run: python -I -B score_app.py --app-repo /path/to/NextGenWebApps --input <dir with the three files> --out scores.csv"""
import argparse, glob, logging, os, sys, threading, time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--app-repo", required=True); ap.add_argument("--input", required=True); ap.add_argument("--out", required=True)
args = ap.parse_args(); inp = Path(args.input).resolve()
sys.path.insert(0, str(Path(args.app_repo).resolve())); sys.dont_write_bytecode = True
from app import app
from playwright.sync_api import sync_playwright
from werkzeug.serving import make_server
logging.getLogger("werkzeug").setLevel(50)
server = make_server("127.0.0.1", 0, app, threaded=True)
threading.Thread(target=server.serve_forever, daemon=True).start()
chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
with sync_playwright() as p:
    b = p.chromium.launch(executable_path=chrome, args=["--no-sandbox", "--disable-dev-shm-usage"])
    page = b.new_page(accept_downloads=True); page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
    page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
    page.locator("#local-hits").wait_for(state="attached")
    page.set_input_files("#local-hits", str(inp / "library_matches.csv"))
    page.set_input_files("#local-mgf", str(inp / "query_spectra.mgf"))
    page.set_input_files("#local-quant", str(inp / "feature_table.csv"))
    page.select_option("#local-rt-unit", "sec")
    t = time.time()
    page.click("#local-btn", force=True)
    page.wait_for_selector("#download-btn", state="visible", timeout=600000)
    page.wait_for_timeout(2000)
    print(f"scored in {time.time() - t:.0f} s")
    print("page text:", " | ".join(page.locator("#summary").inner_text().split("\n"))[:1500])
    with page.expect_download() as d:
        page.click("#download-btn")
    d.value.save_as(args.out)
    b.close()
server.shutdown()

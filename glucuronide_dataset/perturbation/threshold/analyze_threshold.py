"""Exploratory: the same measures at minimum cosine 0.5, 0.6 and 0.7 from the Everything Bagel searches.

Run after fetch.py: python -I -B analyze_threshold.py --app-repo /path/to/NextGenWebApps
Grading, bootstrap and decision rule are those of ../analyze.py. Writes results/*.csv.
"""
import argparse
import glob
import logging
import os
import sys
import threading
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PERT = HERE.parent
OUT = HERE / "results"
THRESHOLDS = (0.5, 0.6, 0.7)

src = (PERT / "analyze.py").read_text()
base = {"__file__": str(PERT / "analyze.py"), "__name__": "analyze"}
exec(compile(src[:src.rindex("\nmain()")], "analyze.py", "exec"), base)

SET = """(rows) => { window.__all = ebRowsToLibraryMatches(rows).map(function (m, i) {
    m.LibMZ = rows[i].library_precursor_mz; m.rid = String(i); return m; }); window.__mgf = null; }"""
SUBSET = """([t, drop]) => { var gone = new Set(drop);
    window.__raw = window.__all.filter(function (r) { return +r.MQScore >= t && !gone.has(r.rid); });
    return window.__raw.length; }"""
SCORE = base["SCORE"].replace('workflowChoice: "librarysearch"', 'workflowChoice: "eb"')


def run_app(repo):
    sys.path.insert(0, str(repo))
    sys.dont_write_bytecode = True
    from app import app
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    evaluation = pd.read_csv(PERT.parent / "data/evaluation_per_compound.csv")
    out = {}
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox", "--disable-dev-shm-usage"])
            for mode in ("neg", "pos"):
                page = browser.new_page()
                page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
                page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
                table = pd.read_csv(PERT.parent / f"data/task/perturbed_{mode}_top10.tsv", sep="\t", dtype=str,
                                    keep_default_na=False)
                table = table[["query_scan", "query_precursor_mz", "delta_mz", "cosine", "matched_peaks", "NAME", "SMILES",
                               "INCHI", "INCHIAUX", "ADDUCT", "library_filename", "USI", "library_precursor_mz"]]
                for i in range(0, len(table), 4000):  # in chunks: one large argument closes the page
                    page.evaluate("([i, rows]) => { if (!i) window.__in = []; window.__in.push(...rows); }",
                                  [i, table.iloc[i:i + 4000].to_dict("records")])
                page.evaluate("() => (" + SET + ")(window.__in)")
                mgf = (PERT / f"glucuronide_perturbed_{mode}.mgf").read_text()
                smap = pd.read_csv(PERT / f"scan_map_{mode}.tsv", sep="\t")
                truth = evaluation[evaluation["mode"] == mode].set_index("scan")
                for t in THRESHOLDS:
                    page.evaluate(SUBSET, [t, []])
                    for variant, g in smap.groupby("variant", sort=False):
                        r = page.evaluate(SCORE, [g.scan.tolist(), mgf])
                        out[(t, mode, variant)] = (pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"]), g)
                    # correct compound removed from the control hits
                    hits, _, g = out[(t, mode, "control")]
                    feature = hits["#Scan#"].astype(int).map(g.set_index("scan").feature)
                    drop = []
                    for f, smiles, inchi, name, rid in zip(feature, hits.Smiles.fillna(""), hits.INCHI.fillna(""),
                                                           hits.Compound_Name, hits.rid):
                        key = base["structure"](str(smiles), str(inchi))
                        truth_name = truth.loc[f].truth_name
                        right = {x[0] for x in base["truth_keys"](mode, truth_name)}
                        if (key and key[0] in right) or (not key and base["hit_name"](name) == base["hit_name"](truth_name)):
                            drop.append(rid)
                    page.evaluate(SUBSET, [t, drop])
                    r = page.evaluate(SCORE, [g.scan.tolist(), mgf])
                    out[(t, mode, "removed")] = (pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"]),
                                                 g.assign(variant="removed"))
                    print(mode, t, "scored", flush=True)
                page.close()
            browser.close()
    finally:
        server.shutdown()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app-repo", required=True)
    repo = Path(ap.parse_args().app_repo).resolve()
    OUT.mkdir(exist_ok=True)
    scored = run_app(repo)
    evaluation = pd.read_csv(PERT.parent / "data/evaluation_per_compound.csv")
    rows = []
    for (t, mode, variant), (hits, scores, smap) in scored.items():
        truth = evaluation[evaluation["mode"] == mode].set_index("scan")
        if len(hits):
            m = hits.assign(scan=hits["#Scan#"].astype(int)).merge(smap[["scan", "precursor_mz"]], on="scan")
            off = (m.SpecMZ.astype(float) - m.precursor_mz).abs().max()
            assert off < 0.002, (mode, variant, "scan numbers do not match the files", off)
        rows += [dict(r, threshold=t) for r in base["evaluate_variant"](mode, variant, hits, scores, smap, truth)]
    d = pd.DataFrame(rows)
    had = d[d.threshold == 0.7].set_index(["mode", "variant", "feature"]).hit.astype(bool)
    d["group"] = np.where(had.reindex(pd.MultiIndex.from_frame(d[["mode", "variant", "feature"]])).to_numpy(),
                          "hit_at_0.7", "recovered")
    d.to_csv(OUT / "per_query.csv", index=False)
    acc, flag = [], []
    for t, x in d.groupby("threshold"):
        parts = [("all", x)]
        if t < 0.7:
            parts.append(("hit_at_0.7", x[(x.variant == "control") | (x.group == "hit_at_0.7")]))
            parts.append(("recovered", x[(x.variant == "control") | ((x.group == "recovered") & x.hit.astype(bool))]))
        for name, part in parts:
            a, f = base["summarize"](part)
            if name != "all":  # the control rows are only there as the reference
                a, f = a[a.variant != "control"], f[f.variant != "control"]
            acc.append(a.assign(threshold=t, group=name))
            flag.append(f.assign(threshold=t, group=name))
    pd.concat(acc).to_csv(OUT / "accuracy.csv", index=False)
    pd.concat(flag).to_csv(OUT / "flagging.csv", index=False)


main()

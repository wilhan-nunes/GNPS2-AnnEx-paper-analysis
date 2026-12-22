"""Score the perturbed-spectrum searches with the web app and compare with top cosine, as set out in protocol.md.

Run from anywhere: python -I -B analyze.py --app-repo /path/to/NextGenWebApps
Each variant is scored as its own table. Writes results/*.csv.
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
TASKS = {"neg": "e65084a756844fcf973ab229147f8d61", "pos": "12663fe043e04c509d86b029e57ceb89"}
SEED, N_BOOT = 20261207, 2000

# structure(), hit_name(), auc() as used for the main evaluation
src = (ROOT / "scripts/evaluate.py").read_text()
ev = {"__file__": str(ROOT / "scripts/evaluate.py"), "__name__": "evaluate"}
exec(compile(src[:src.rindex("\nmain()")], "evaluate.py", "exec"), ev)
structure, auc, PROTON = ev["structure"], ev["auc"], ev["PROTON"]


def hit_name(name):
    """As in evaluate.py, ignoring the collision-energy suffix of this workflow's names."""
    return ev["hit_name"](re.sub(r"\s+-\s+[\d.]+\s*eV", "", str(name)))

LOAD = """async (task) => { window.__raw = await loadLibraryMatches(task, "librarysearch");
  window.__mgf = null; return [window.__raw.length, Object.keys(window.__raw[0])]; }"""
SCORE = """async ([scans, mgf]) => {
  if (!RDKitMod) await loadRDKit();
  var want = new Set(scans.map(String));
  var rows = window.__raw.filter(function (r) { return want.has(String(r["#Scan#"])); })
    .map(function (r) { return Object.assign({}, r); });
  if (!rows.length) return {hits: [], scores: []};
  var normalized = normalizeLibraryMatchesTable(rows);
  if (normalized.some(function (r) { return !isValidField(r.Smiles) && isValidField(r.INCHI); }))
    await deriveSmilesFromInchi(normalized, function () {});
  if (!window.__mgf) window.__mgf = parseMgf(mgf);
  var s = computeScanLevelConfidence(normalized, {taskId: "local", workflowChoice: "librarysearch", mgfIndex: window.__mgf});
  return {hits: normalized.map(function (r) { return Object.assign({}, r, {app_key: canonicalStructureKey(r)}); }), scores: s.map(function (r) { return {scan: +r.scan, structure_key: r.structure_key,
      top_compound: r.top_compound, score: r.confidence_score, label: r.confidence_label,
      query_peaks: r.query_peak_count}; })};
}"""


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
    evaluation = pd.read_csv(ROOT / "data/evaluation_per_compound.csv")
    out = {}
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
            for mode, task in TASKS.items():
                page = browser.new_page()
                page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
                page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
                n, columns = page.evaluate(LOAD, task)
                print(mode, "rows from task:", n, "| columns:", columns, flush=True)
                mgf = (HERE / f"glucuronide_perturbed_{mode}.mgf").read_text()
                smap = pd.read_csv(HERE / f"scan_map_{mode}.tsv", sep="\t")
                truth = evaluation[evaluation["mode"] == mode].set_index("scan")
                for variant, g in smap.groupby("variant", sort=False):
                    r = page.evaluate(SCORE, [g.scan.tolist(), mgf])
                    out[(mode, variant)] = (pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"]), g)
                    print(mode, variant, "scored", len(r["scores"]), "of", len(g), flush=True)
                # "correct compound removed": drop the correct planar structure from the control hits
                hits, _, g = out[(mode, "control")]
                keys = [structure(str(s), str(i)) for s, i in zip(hits.Smiles.fillna(""), hits.INCHI.fillna(""))]
                feature = hits["#Scan#"].astype(int).map(g.set_index("scan").feature)
                names = hits.Compound_Name.map(hit_name)
                drop = np.zeros(len(hits), bool)
                for k, (f, key, name) in enumerate(zip(feature, keys, names)):
                    t = truth.loc[f]
                    right = {x[0] for x in truth_keys(mode, t.truth_name)}
                    drop[k] = (key is not None and key[0] in right) or (key is None and name == hit_name(t.truth_name))
                dropped = [f"{a}|{b}" for a, b in zip(hits["#Scan#"][drop], hits.SpectrumID[drop])]
                n_dropped = page.evaluate("""(dropped) => {
                    var gone = new Set(dropped), before = window.__raw.length;
                    window.__raw = window.__raw.filter(function (x) { return !gone.has(x["#Scan#"] + "|" + x.SpectrumID); });
                    return before - window.__raw.length; }""", dropped)
                print(mode, "removed variant: rows dropped", n_dropped, "expected", int(drop.sum()), flush=True)
                assert n_dropped >= int(drop.sum()), "correct hits were not all removed"
                r = page.evaluate(SCORE, [g.scan.tolist(), mgf])
                out[(mode, "removed")] = (pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"]), g.assign(variant="removed"))
                page.close()
            browser.close()
    finally:
        server.shutdown()
    return out


_KEYS = {}


def truth_keys(mode, name):
    """All (key, formula, mass) entries listed under this compound name."""
    if mode not in _KEYS:
        listname = {"pos": "POS", "neg": "Neg"}[mode]
        lst = pd.read_csv(ev["LISTS"] / f"All_list_glucuronide_For_Library_generation_Workflow_{listname}_20261030_Final.csv",
                          encoding="utf-8-sig")
        table = {}
        for r in lst.itertuples():
            s = structure(r.SMILES)
            if s:
                table.setdefault(ev["base_name"](r.compound_name), set()).add(s)
        _KEYS[mode] = table
    return _KEYS[mode].get(ev["base_name"](name), set())


def evaluate_variant(mode, variant, hits, scores, smap, truth):
    rows = []
    sign = 1 if mode == "pos" else -1
    if len(hits):
        st = [structure(str(s), str(i)) for s, i in zip(hits.Smiles.fillna(""), hits.INCHI.fillna(""))]
        hits = hits.assign(scan=hits["#Scan#"].astype(int), cosine=hits.MQScore.astype(float),
                           peaks=pd.to_numeric(hits.SharedPeaks, errors="coerce").fillna(0),
                           key=[x[0] if x else "" for x in st], formula=[x[1] if x else "" for x in st],
                           plain=hits.Compound_Name.map(hit_name))
        single = hits[hits.formula != ""].groupby("plain").formula.agg(lambda f: f.iloc[0] if f.nunique() == 1 else "")
        hits.loc[hits.formula == "", "formula"] = hits.loc[hits.formula == "", "plain"].map(single).fillna("")
        hits = hits.sort_values(["scan", "cosine", "peaks"], ascending=[True, False, False])
    grouped = dict(tuple(hits.groupby("scan"))) if len(hits) else {}
    scored = scores.set_index("scan") if len(scores) else scores
    for m in smap.itertuples():
        t = truth.loc[m.feature]
        entries = truth_keys(mode, t.truth_name)
        formula = t.compound.split("|")[1]
        keys = {k for k, f, _ in entries if f == formula}
        ion = next(mass for _, f, mass in entries if f == formula) + sign * PROTON
        rec = dict(mode=mode, variant=variant, feature=m.feature, compound=t.compound, hit=m.scan in grouped)
        if m.scan not in grouped:
            rows.append(rec)
            continue
        g, a = grouped[m.scan], scored.loc[m.scan]

        def judge(h):
            if h.formula:
                return h.formula == formula, h.key in keys
            lib_mz = float(getattr(h, "LibMZ", 0) or 0)
            if not lib_mz:
                err = float(h.MZErrorPPM or 0)
                lib_mz = float(h.SpecMZ) / (1 + err / 1e6)
            ok = h.plain == hit_name(t.truth_name) or (
                h.Adduct == ("[M+H]+" if sign > 0 else "[M-H]-") and abs(lib_mz - ion) / ion * 1e6 <= 10)
            return ok, False

        mine = g[g.app_key == a.structure_key]
        if not len(mine):
            mine = g[g.key == a.structure_key]
        if not len(mine):
            mine = g[g.plain == hit_name(a.top_compound)]
        if not len(mine):
            assert a.structure_key == "UNKNOWN_STRUCTURE", (mode, variant, m.scan, a.top_compound, a.structure_key)
            mine = g[g.key == ""]
        app_hit, top_hit = next(mine.itertuples()), next(g.itertuples())
        other = g[(g.key != "") & (g.key != app_hit.key)]
        al, as_ = judge(app_hit)
        tl, ts = judge(top_hit)
        rec.update(top_key=top_hit.key, app_structure=app_hit.key, label=a.label, score=a.score, app_formula=al, app_exact=as_, top_formula=tl, top_exact=ts,
                   top_cosine=top_hit.cosine, f_app=100 - a.score, f_cosine=1 - mine.cosine.max(),
                   f_gap=-(mine.cosine.max() - other.cosine.max()) if len(other) else -1.0)
        rows.append(rec)
    return rows


def boot_index(compounds, rng):
    names = np.unique(compounds)
    index = [np.flatnonzero(compounds == c) for c in names]
    return [np.concatenate([index[i] for i in rng.integers(0, len(index), len(index))]) for _ in range(N_BOOT)]


def interval(x):
    return np.nanpercentile(x, [2.5, 97.5]).round(3)


def summarize(d):
    rng = np.random.default_rng(SEED)
    acc, flag = [], []
    for (mode, variant), t in d.groupby(["mode", "variant"], sort=False):
        control = d[(d["mode"] == mode) & (d.variant == "control")].set_index("feature")
        h = t[t.hit.astype(bool)]
        row = dict(mode=mode, variant=variant, queries=len(t), no_hit=int((~t.hit.astype(bool)).sum()))
        both = h.set_index("feature").top_cosine.sub(control.top_cosine).dropna()
        row["median_top_cosine"] = round(h.top_cosine.median(), 3)
        row["median_cosine_change"] = round(both.median(), 3)
        for level in ("formula", "exact"):
            app = t[f"app_{level}"].fillna(False).astype(bool).to_numpy()
            top = t[f"top_{level}"].fillna(False).astype(bool).to_numpy()
            diff = app.astype(float) - top.astype(float)
            idx = boot_index(t.compound.to_numpy(), rng)
            lo, hi = interval([diff[i].mean() for i in idx])
            row.update({f"app_{level}_pct_of_all": round(100 * app.mean(), 1),
                        f"top_{level}_pct_of_all": round(100 * top.mean(), 1),
                        f"app_{level}_pct_of_hits": round(100 * app[t.hit.astype(bool)].mean(), 1),
                        f"app_minus_top_{level}": round(100 * diff.mean(), 1),
                        f"app_minus_top_{level}_lo": round(100 * lo, 1), f"app_minus_top_{level}_hi": round(100 * hi, 1)})
        acc.append(row)
        k = h[h.label != "Structure unknown"]
        for level in ("formula", "exact"):
            # "removed": the wrong answers after removal against the correct answers of the control
            if variant == "removed":
                c = control[control.hit.astype(bool) & (control.label != "Structure unknown")].reset_index()
                c = c[c[f"app_{level}"].astype(bool)]
                u = pd.concat([c, k[~k[f"app_{level}"].astype(bool)]])
            else:
                u = k
            wrong = ~u[f"app_{level}"].astype(bool).to_numpy()
            if wrong.sum() < 5 or (~wrong).sum() < 5:
                flag.append(dict(mode=mode, variant=variant, level=level, wrong=int(wrong.sum()),
                                 correct=int((~wrong).sum())))
                continue
            flagged = (u.label != "Consistent evidence").to_numpy()
            w = np.ones(len(u))
            row = dict(mode=mode, variant=variant, level=level, wrong=int(wrong.sum()), correct=int((~wrong).sum()),
                       wrong_flagged_pct=round(100 * flagged[wrong].mean(), 1),
                       correct_flagged_pct=round(100 * flagged[~wrong].mean(), 1))
            idx = boot_index(u.compound.to_numpy(), rng)
            boots = {}
            for m in ("app", "cosine", "gap"):
                x = u[f"f_{m}"].to_numpy(float)
                row[f"auc_{m}"] = round(auc(x, wrong, w), 3)
                boots[m] = np.array([auc(x[i], wrong[i], w[i]) if wrong[i].any() and (~wrong[i]).any() else np.nan
                                     for i in idx])
                row[f"auc_{m}_lo"], row[f"auc_{m}_hi"] = interval(boots[m])
            for m in ("cosine", "gap"):
                row[f"app_minus_{m}"] = round(row["auc_app"] - row[f"auc_{m}"], 3)
                row[f"app_minus_{m}_lo"], row[f"app_minus_{m}_hi"] = interval(boots["app"] - boots[m])
            flag.append(row)
    return pd.DataFrame(acc), pd.DataFrame(flag)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app-repo", required=True)
    repo = Path(ap.parse_args().app_repo).resolve()
    OUT.mkdir(exist_ok=True)
    scored = run_app(repo)
    evaluation = pd.read_csv(ROOT / "data/evaluation_per_compound.csv")
    rows = []
    for (mode, variant), (hits, scores, smap) in scored.items():
        truth = evaluation[evaluation["mode"] == mode].set_index("scan")
        # the search must refer to the spectra we wrote: precursor m/z has to agree with the scan map
        if len(hits):
            m = hits.assign(scan=hits["#Scan#"].astype(int)).merge(smap[["scan", "precursor_mz"]], on="scan")
            off = (m.SpecMZ.astype(float) - m.precursor_mz).abs()
            assert off.max() < 0.002, (mode, variant, "scan numbers do not match the files", off.max())
        rows += evaluate_variant(mode, variant, hits, scores, smap, truth)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "per_query.csv", index=False)
    acc, flag = summarize(d)
    acc.to_csv(OUT / "accuracy.csv", index=False)
    flag.to_csv(OUT / "flagging.csv", index=False)
    pd.set_option("display.width", 250)
    print(acc.T.to_string() if len(acc) < 3 else acc.to_string(index=False))
    print(flag.to_string(index=False))


main()

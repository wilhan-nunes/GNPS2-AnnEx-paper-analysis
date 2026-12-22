"""Score the filtered hits with the web application and grade them against the assigned standards (rules: protocol.md).

Run: python -I -B evaluate_lipids.py --app-repo /path/to/NextGenWebApps
"""
import argparse, csv, glob, logging, os, re, sys, threading
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
SET = """(rows) => { window.__all = ebRowsToLibraryMatches(rows).map(function (m, i) { m.rid = String(i); return m; }); window.__mgf = null; }"""
SCORE = """async ([scans, mgf]) => {
  if (!RDKitMod) await loadRDKit();
  var want = new Set(scans.map(String));
  var rows = window.__all.filter(function (r) { return want.has(String(r["#Scan#"])); }).map(function (r) { return Object.assign({}, r); });
  if (!rows.length) return {hits: [], scores: []};
  var normalized = normalizeLibraryMatchesTable(rows);
  if (normalized.some(function (r) { return !isValidField(r.Smiles) && isValidField(r.INCHI); })) await deriveSmilesFromInchi(normalized, function () {});
  if (!window.__mgf) window.__mgf = parseMgf(mgf);
  var s = computeScanLevelConfidence(normalized, {taskId: "local", workflowChoice: "eb", mgfIndex: window.__mgf});
  return {hits: normalized.map(function (r) { return Object.assign({}, r, {app_key: canonicalStructureKey(r)}); }),
          scores: s.map(function (r) { return {scan: +r.scan, structure_key: r.structure_key, top_compound: r.top_compound, score: r.confidence_score, label: r.confidence_label}; })};
}"""

def structure(smiles, inchi=""):
    mol = Chem.MolFromSmiles(smiles) if smiles and smiles not in ("N/A", "nan") else None
    if mol is None and inchi.startswith("InChI="): mol = Chem.MolFromInchi(inchi)
    if mol is None: return None
    mol = max(Chem.GetMolFrags(mol, asMols=True), key=lambda f: f.GetNumHeavyAtoms())
    formula = re.sub(r"[+-]\d*$", "", rdMolDescriptors.CalcMolFormula(mol))
    flat = Chem.Mol(mol); Chem.RemoveStereochemistry(flat)
    return Chem.MolToInchiKey(flat)[:14], formula

CLASS_NAME = [("glycerophospholipid", r"\b(PC|PE|PG|PS|PI|PA|LPC|LPE|LysoPC|LysoPE|CL)\b|phosphocholine|phosphoethanolamine|phosphoglycerol|cardiolipin|lysophosph"),
              ("glyceride", r"\b(TG|TAG|DG|DAG|MG|MAG)\b|triacylglycerol|diacylglycerol|glyceryl|tri(palmitin|olein|myristin|caprin)"),
              ("sphingolipid", r"ceramide|\bCer\b|sphingomyelin|\bSM\b|sphingosine|sphinganine|cerebroside|sphingo"),
              ("acylcarnitine", r"carnitine"), ("fatty acid", r"\bacid\b|ate$|oate$")]
def class_of(row_name, key_class):
    if key_class: return key_class
    for c, rx in CLASS_NAME:
        if re.search(rx, row_name, re.I): return c
    return "unknown"

PAT = {"glycerophospholipid": "P(=O)(O)(O)OC", "sphingolipid": "[NX3][CH]([CH2]O)[CH](O)", "glyceride": "[CH2](OC(=O))[CH](O*)[CH2]",
       "acylcarnitine": "C[N+](C)(C)CC(CC(=O)[O-,OH])OC(=O)", "fatty acid": "[CX3](=O)[OX2H1,OX1-]"}
PAT = {k: Chem.MolFromSmarts(v) for k, v in PAT.items()}
def class_from_structure(smiles, inchi):
    mol = Chem.MolFromSmiles(smiles) if smiles and smiles not in ("N/A", "nan") else (Chem.MolFromInchi(inchi) if inchi.startswith("InChI=") else None)
    if mol is None: return ""
    for k in ("glycerophospholipid", "sphingolipid", "glyceride", "acylcarnitine", "fatty acid"):
        if mol.HasSubstructMatch(PAT[k]): return k
    return "other"

def run(repo, mode, variant):
    sys.path.insert(0, str(repo)); sys.dont_write_bytecode = True
    from app import app
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    hits = pd.read_csv(HERE / mode / f"hits_{variant}.tsv", sep="\t", dtype=str, keep_default_na=False)
    cols = ["query_scan", "query_precursor_mz", "delta_mz", "cosine", "matched_peaks", "NAME", "SMILES", "INCHI", "INCHIAUX", "ADDUCT", "library_filename", "USI", "library_precursor_mz", "FORMULA"]
    assign = pd.read_csv(HERE / f"assignment_{mode}.csv")
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=chrome, args=["--no-sandbox", "--disable-dev-shm-usage"])
        page = b.new_page(); page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
        page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
        page.evaluate("(rows) => { window.__in = rows; }", [])
        for i in range(0, len(hits), 2000):
            page.evaluate("([i, rows]) => { if (!i) window.__in = []; window.__in.push(...rows); }", [i, hits[cols].iloc[i:i + 2000].to_dict("records")])
        page.evaluate("() => (" + SET + ")(window.__in)")
        r = page.evaluate(SCORE, [[str(x) for x in assign.feature], (HERE / mode / "features.mgf").read_text()])
        b.close()
    server.shutdown()
    return assign, hits, pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"])

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--app-repo", required=True); ap.add_argument("--variant", default="main"); args = ap.parse_args(); repo = Path(args.app_repo).resolve(); V = args.variant
    std = {r["smiles"]: r for r in csv.DictReader(open(HERE / "lipid_standards_MTBLS1861.csv"))}
    rows = []
    for mode in ("pos", "neg"):
        assign, raw, nh, scores = run(repo, mode, V)
        sc = scores.set_index("scan") if len(scores) else scores
        for a in assign.itertuples():
            truth = structure(a.smiles); tclass = std[a.smiles]["class_by_structure"]
            rec = dict(mode=mode, feature=a.feature, standard=a.standard, true_class=tclass, true_formula=truth[1], file=a.file, ce=a.ce)
            g = nh[nh["#Scan#"].astype(str) == str(a.feature)].copy() if len(nh) else nh
            if not len(g): rows.append(dict(rec, hit=False)); continue
            fm = dict(zip(raw.USI + "|" + raw.query_scan, raw.FORMULA))
            g["FORMULA"] = [fm.get(u + "|" + str(a.feature), "") for u in g.library_usi]
            g["cos"] = g.MQScore.astype(float); g["pk"] = pd.to_numeric(g.SharedPeaks, errors="coerce").fillna(0)
            g = g.sort_values(["cos", "pk"], ascending=[False, False])
            st = [structure(s, i) for s, i in zip(g.Smiles.fillna(""), g.INCHI.fillna(""))]
            g["key"] = [x[0] if x else "" for x in st]
            g["formula"] = [x[1] if x else "" for x in st]
            def judge(h):
                f = h.formula or str(h.FORMULA or "")
                cl = class_of(h.Compound_Name, class_from_structure(h.Smiles, h.INCHI))
                return dict(cls=cl == tclass, formula=bool(f) and f == truth[1], planar=bool(h.key) and h.key == truth[0], has_structure=bool(h.key))
            s = sc.loc[a.feature]
            mine = g[g.app_key == s.structure_key]
            if not len(mine): mine = g[g.key == s.structure_key]
            if not len(mine): mine = g.iloc[:1]
            app, top = judge(next(mine.itertuples())), judge(next(g.itertuples()))
            pool = any(judge(h)["planar"] for h in g.itertuples())
            rows.append(dict(rec, hit=True, n_hits=len(g), top_cosine=round(g.cos.iloc[0], 3), label=s.label, score=round(s.score, 1),
                             app_name=str(s.top_compound)[:40], top_name=str(g.Compound_Name.iloc[0])[:40], top_library=g.LibraryName.iloc[0],
                             app_class=app["cls"], top_class=top["cls"], app_formula=app["formula"], top_formula=top["formula"],
                             app_planar=app["planar"], top_planar=top["planar"], app_has_structure=app["has_structure"], correct_in_hits=pool))
    d = pd.DataFrame(rows); d.to_csv(HERE / ("evaluation_per_standard.csv" if V == "main" else f"evaluation_per_standard_{V}.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_colwidth", 30)
    print(d[["mode", "standard", "true_class", "ce", "hit", "n_hits", "top_cosine", "label", "top_library", "app_class", "app_formula", "app_planar", "top_planar", "correct_in_hits"]].to_string(index=False))
main()

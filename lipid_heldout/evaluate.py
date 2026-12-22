"""Held-out lipid test (rules: protocol.md): filter hits per condition, score with the web app, grade, compare with baselines.

Run: python -I -B evaluate.py --app-repo /path/to/NextGenWebApps
Conditions: present = without the query's source family and near-duplicates; absent = additionally without the query's planar structure.
"""
import argparse, glob, logging, os, re, sys, threading
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
SEED, N_BOOT = 20261209, 2000
FAMILY_FILES = {"MassBank+MoNA": {"MASSBANK.mgf", "MONA.mgf"}, "NIST14-MATCHES": {"GNPS-NIST14-MATCHES.mgf"},
                "GNPS-LIBRARY": {"GNPS-LIBRARY.mgf"}, "IOBA-NHC": {"GNPS-IOBA-NHC.mgf"}}
COLS = ["query_scan", "query_precursor_mz", "delta_mz", "cosine", "matched_peaks", "NAME", "SMILES", "INCHI", "INCHIAUX", "ADDUCT",
        "library_filename", "USI", "library_precursor_mz", "SPECTRUMID", "FORMULA"]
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
PAT = {"glycerophospholipid": "P(=O)(O)(O)OC", "sphingolipid": "[NX3][CH]([CH2]O)[CH](O)", "glyceride": "[CH2](OC(=O))[CH](O*)[CH2]",
       "acylcarnitine": "C[N+](C)(C)CC(CC(=O)[O-,OH])OC(=O)", "fatty acid": "[CX3](=O)[OX2H1,OX1-]"}
PAT = {k: Chem.MolFromSmarts(v) for k, v in PAT.items()}
NAME_CLASS = [("glycerophospholipid", r"\b(PC|PE|PG|PS|PI|PA|LPC|LPE|LysoPC|LysoPE|CL)\b|phosphocholine|phosphoethanolamine|phosphoglycerol|phosphoserine|phosphoinositol|cardiolipin"),
              ("glyceride", r"\b(TG|TAG|DG|DAG|MG|MAG)\b|triacylglycerol|diacylglycerol|glyceryl"),
              ("sphingolipid", r"ceramide|\bCer\b|sphingomyelin|\bSM\b|sphingosine|sphinganine|cerebroside"),
              ("acylcarnitine", r"carnitine"), ("fatty acid", r"\bacid\b")]


def structure(smiles, inchi=""):
    mol = Chem.MolFromSmiles(smiles) if smiles and smiles not in ("N/A", "nan") else None
    if mol is None and str(inchi).startswith("InChI="): mol = Chem.MolFromInchi(inchi)
    if mol is None: return None
    mol = max(Chem.GetMolFrags(mol, asMols=True), key=lambda f: f.GetNumHeavyAtoms())
    formula = re.sub(r"[+-]\d*$", "", rdMolDescriptors.CalcMolFormula(mol))
    flat = Chem.Mol(mol); Chem.RemoveStereochemistry(flat)
    cls = next((k for k, p in PAT.items() if mol.HasSubstructMatch(p)), "other")
    return Chem.MolToInchiKey(flat)[:14], formula, cls


def hit_class(info, name):
    if info: return info[2]
    return next((c for c, rx in NAME_CLASS if re.search(rx, name, re.I)), "unknown")


def auc(flag, wrong):
    order = np.argsort(-flag, kind="stable"); f, x = flag[order], wrong[order]
    last = np.r_[f[1:] != f[:-1], True]
    tpr = np.r_[0, np.cumsum(x)[last] / x.sum()]; fpr = np.r_[0, np.cumsum(~x)[last] / (~x).sum()]
    return np.trapz(tpr, fpr)


def prepare():
    q = pd.read_csv(HERE / "queries.tsv", sep="\t", dtype={"query": int})
    raw = pd.read_csv(HERE / "search/library_raw.tsv", sep="\t", dtype=str, keep_default_na=False, index_col=False)
    raw["scan"] = raw.query_scan.astype(int); raw["cos"] = raw.cosine.astype(float); raw["pk"] = pd.to_numeric(raw.matched_peaks, errors="coerce").fillna(0)
    info = {}
    for s, i in set(zip(raw.SMILES, raw.INCHI)): info[(s, i)] = structure(s, i)
    raw["key"] = [info[(s, i)][0] if info[(s, i)] else "" for s, i in zip(raw.SMILES, raw.INCHI)]
    raw["formula_s"] = [info[(s, i)][1] if info[(s, i)] else "" for s, i in zip(raw.SMILES, raw.INCHI)]
    raw["class_s"] = [hit_class(info[(s, i)], n) for s, i, n in zip(raw.SMILES, raw.INCHI, raw.NAME)]
    raw["formula_h"] = np.where(raw.formula_s != "", raw.formula_s, raw.FORMULA)
    qd = q.set_index("query")
    fam_files = raw.scan.map(lambda s: FAMILY_FILES[qd.at[s, "source_family"]])
    in_family = np.array([lf in ff for lf, ff in zip(raw.library_filename, fam_files)])
    same = raw.key.to_numpy() == raw.scan.map(qd.planar_key).to_numpy()
    near_dup = same & (raw.cos.to_numpy() >= 0.99)
    own = np.array([sp == str(qd.at[s, "spectrum_id"]) and lf == qd.at[s, "source_library"] + ".mgf" for sp, lf, s in zip(raw.SPECTRUMID, raw.library_filename, raw.scan)])
    conds = {}
    base = raw[~in_family & ~near_dup]
    for name, g in (("present", base), ("absent", base[base.key != base.scan.map(qd.planar_key)])):
        g = g[g.cos >= 0.7].sort_values(["scan", "cos", "pk"], ascending=[True, False, False], kind="stable").groupby("scan").head(10)
        conds[name] = g
    return q, raw, conds, own


def run_app(repo, conds, q):
    sys.path.insert(0, str(repo)); sys.dont_write_bytecode = True
    from app import app
    from playwright.sync_api import sync_playwright
    from werkzeug.serving import make_server
    logging.getLogger("werkzeug").setLevel(50)
    server = make_server("127.0.0.1", 0, app, threaded=True); threading.Thread(target=server.serve_forever, daemon=True).start()
    chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
    mgf = (HERE / "queries.mgf").read_text(); out = {}
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=chrome, args=["--no-sandbox", "--disable-dev-shm-usage"])
        for name, g in conds.items():
            page = b.new_page(); page.route("**/analytics.gnps2.org/**", lambda r: r.abort())
            page.goto(f"http://127.0.0.1:{server.server_port}/gnps2_annex")
            rows = g[COLS].to_dict("records")
            for i in range(0, len(rows), 2000):
                page.evaluate("([i, rows]) => { if (!i) window.__in = []; window.__in.push(...rows); }", [i, rows[i:i + 2000]])
            page.evaluate("() => (" + SET + ")(window.__in)")
            r = page.evaluate(SCORE, [[str(x) for x in sorted(g.scan.unique())], mgf])
            out[name] = (pd.DataFrame(r["hits"]), pd.DataFrame(r["scores"])); page.close()
        b.close()
    server.shutdown(); return out


def grade(q, conds, scored):
    rows = []
    for name, (nh, sc) in scored.items():
        scs = sc.set_index("scan"); g_all = conds[name]
        for r in q.itertuples():
            qcls = r[6]
            rec = dict(condition=name, query=r.query, family=r.source_family, cls=r[6], chain_resolved=bool(r.chain_resolved), compound=r.planar_key, name=r.name)
            g = nh[nh["#Scan#"].astype(str) == str(r.query)] if len(nh) else nh
            if not len(g): rows.append(dict(rec, hit=False)); continue
            raw = g_all[g_all.scan == r.query].reset_index(drop=True)
            g = g.assign(cos=g.MQScore.astype(float)).reset_index(drop=True)
            info = [structure(s, i) for s, i in zip(g.Smiles.fillna(""), g.INCHI.fillna(""))]
            g["key"] = [x[0] if x else "" for x in info]
            g["fh"] = [x[1] if x else "" for x in info]
            g["cs"] = [hit_class(x, n) for x, n in zip(info, g.Compound_Name)]
            fm = dict(zip(raw.USI, raw.FORMULA)); g["fh"] = [a or fm.get(u, "") for a, u in zip(g.fh, g.library_usi)]
            s = scs.loc[r.query]
            mine = g[g.app_key == s.structure_key]
            if not len(mine): mine = g[g.key == s.structure_key]
            if not len(mine): mine = g.iloc[:1]
            a, t = next(mine.itertuples()), next(g.sort_values("cos", ascending=False).itertuples())
            other = g[(g.key != "") & (g.key != a.key)]
            rec.update(hit=True, n_hits=len(g), label=s.label, score=s.score,
                       app_class=a.cs == qcls, top_class=t.cs == qcls, app_formula=a.fh == r.formula, top_formula=t.fh == r.formula,
                       app_planar=bool(a.key) and a.key == r.planar_key, top_planar=bool(t.key) and t.key == r.planar_key,
                       app_has_structure=bool(a.key), correct_in_hits=bool((g.key == r.planar_key).any()),
                       f_app=100 - s.score, f_cosine=1 - mine.cos.max(), f_gap=-(mine.cos.max() - other.cos.max()) if len(other) else -1.0,
                       app_library=a.LibraryName)
            rows.append(rec)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--app-repo", required=True); repo = Path(ap.parse_args().app_repo).resolve()
    q, raw, conds, own = prepare()
    # descriptive: structures by library, hits per condition
    out = [f"raw rows {len(raw)}; queries with a raw hit {raw.scan.nunique()}"]
    for n, g in conds.items():
        has = g.key != ""
        out.append(f"{n}: hits {len(g)} for {g.scan.nunique()} of {len(q)} queries; with a structure {100*has.mean():.1f}%; hits by library: " +
                   "; ".join(f"{k} {len(v)} ({100*(v.key!='').mean():.0f}% struct.)" for k, v in sorted(g.groupby('library_filename'), key=lambda kv: -len(kv[1]))[:6]))
    # ClassyFire / NPClassifier cross-check on each query's own library entry
    s = raw[own]; cf = s[s.CHEMONT_CLASS != ""].merge(q[["query", "class"]], left_on="scan", right_on="query")
    out.append(f"own-entry rows found {len(s)} of {len(q)}; with ChemOnt/NPClassifier class: {len(cf)}")
    out.append("my class vs NPClassifier superclass (own entries): " + str(cf.groupby(["class", "NPCLASSIFIER_SUPERCLASS"]).size().to_dict()))
    scored = run_app(repo, conds, q)
    d = grade(q, conds, scored); d.to_csv(HERE / "evaluation_per_query.csv", index=False)
    (HERE / "evaluation_descriptive.txt").write_text("\n".join(out) + "\n"); print("\n".join(out))
main()

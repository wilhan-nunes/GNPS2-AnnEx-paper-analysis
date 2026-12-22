"""Step 1: run the frozen app (unchanged) on the saved job outputs. Reads no truth."""
import json, pathlib, urllib.parse
from playwright.sync_api import sync_playwright

HERE = pathlib.Path(__file__).parent
TASKS = {"929eae92822847d781055883b6d3b121": "pos", "57ea95ebe3414196ae1123a65b98414f": "neg"}
served, blocked = [], []

def route(r):
    u = urllib.parse.urlparse(r.request.url)
    if u.netloc == "annex.local":
        if u.path == "/":
            return r.fulfill(body=(HERE / "app_frozen_25c9999.html").read_bytes(), content_type="text/html")
        return r.fulfill(status=404)
    if u.netloc == "gnps2.org":
        q = urllib.parse.parse_qs(u.query)
        task, f = q.get("task", [""])[0], q.get("file", [""])[0]
        p = HERE / "inputs" / f"{TASKS.get(task)}_{f.split('/')[-1]}"
        # the feature table only supplies retention times for display, not scores
        if u.path == "/resultfile" and p.is_file() and not f.endswith("aligned_features.csv"):
            served.append(p.name)
            return r.fulfill(body=p.read_bytes(), headers={"access-control-allow-origin": "*"}, content_type="text/plain")
        return r.fulfill(status=404, headers={"access-control-allow-origin": "*"})
    if u.netloc in ("cdn.jsdelivr.net", "pubchem.ncbi.nlm.nih.gov"):
        return r.continue_()
    blocked.append(u.netloc)          # analytics etc.
    return r.abort()

EXPORT = """async ({task, dropMsmls}) => {
  var rows, norm, summary;
  if (!dropMsmls) { norm = lastInputs.normalized; summary = currentSummary; }
  else {
    rows = (await loadLibraryMatches(task, 'eb')).filter(r => !/msmls/i.test(r.LibraryName));
    norm = normalizeLibraryMatchesTable(rows);
    await deriveSmilesFromInchi(norm);
    summary = computeScanLevelConfidence(norm, {taskId: task, workflowChoice: 'eb', mgfIndex: lastInputs.mgfIndex,
      ppmTolerance: activePpmTolerance(), instrument: currentInstrument});
  }
  var byScan = {};
  norm.forEach(r => { var s = String(r['#Scan#']); (byScan[s] = byScan[s] || []).push(r); });
  var pick = (r) => r ? {name: r.Compound_Name, smiles: r.Smiles || '', inchi: r.INCHI || '', inchikey: r.InChIKey || '',
                         library: r.LibraryName, cosine: Number(r.MQScore)} : null;
  var best = (a) => a.reduce((b, r) => (b === null || Number(r.MQScore) > Number(b.MQScore)) ? r : b, null);
  return summary.map(s => {
    var h = byScan[String(s.scan)];
    var app = best(h.filter(r => canonicalStructureKey(r) === s.structure_key));
    var o = Object.assign({}, s); delete o._groups;
    o.app_hit = pick(app); o.cos_hit = pick(best(h));
    return o;
  });
}"""

with sync_playwright() as pw:
    b = pw.chromium.launch()
    for task, mode in TASKS.items():
        page = b.new_page()
        page.route("**/*", route)
        page.goto("http://annex.local/")
        page.evaluate("() => { LOADER_TIMEOUT_MS = 600000; }")  # wait time only; large local file
        page.evaluate("t => runScoring(t, 'eb')", task)
        page.wait_for_function("() => !loadBtn.disabled", timeout=1_800_000, polling=2000)
        status = page.inner_text("#status")
        print(mode, "status:", status, flush=True)
        assert status.startswith("Scored"), status
        assert page.evaluate("lastInputs.mgfIndex !== null"), "MGF not loaded"
        for name, drop in (("all", False), ("nomsmls", True)):
            out = page.evaluate(EXPORT, {"task": task, "dropMsmls": drop})
            (HERE / f"scores_{mode}_{name}.json").write_text(json.dumps(out))
            print(mode, name, "scored features:", len(out),
                  "| shared-peaks source:", sorted({r["shared_peaks_source"] for r in out}), flush=True)
        page.close()
    b.close()
print("served:", sorted(set(served)), "| blocked hosts:", sorted(set(blocked)))

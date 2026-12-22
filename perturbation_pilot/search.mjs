// Local GNPS-style library search with the LibrarySearch_Rust engine bundled in
// NextGenWebApps. One library is indexed at a time; hits are pooled.
//
//   node search.mjs --engine <.../static/library_search/engine> --query q.mgf \
//     --out hits.tsv lib1.mgf [lib2.mgf ...]
// Settings match the paper's benchmark: 0.02 Da precursor and fragment
// tolerance, cosine >= 0.7, >= 3 matched peaks, precursor and window filtering.
import { openSync, readSync, closeSync, readFileSync, writeFileSync, appendFileSync } from "node:fs";
import { basename, join, resolve } from "node:path";

const args = process.argv.slice(2), opt = {}, libs = [];
for (let i = 0; i < args.length; i++) args[i].startsWith("--") ? (opt[args[i].slice(2)] = args[++i]) : libs.push(args[i]);
const engine = resolve(opt.engine);
const { default: init, Library } = await import(join(engine, "library_search_wasm.js"));
await init({ module_or_path: readFileSync(join(engine, "library_search_wasm_bg.wasm")) });
const query = readFileSync(opt.query);
const cols = ["query_scan", "library_file", "spectrum_id", "cosine", "matched_peaks", "query_precursor_mz",
  "library_precursor_mz", "delta_mz"];
writeFileSync(opt.out, cols.join("\t") + "\n");
const chunk = Buffer.alloc(16 << 20);
for (const path of libs) {
  const t0 = Date.now();
  const lib = new Library(JSON.stringify({ fragment_tolerance: 0.02, filter_precursor: true, filter_window: true }));
  lib.begin_file(basename(path));
  const fd = openSync(path, "r");
  for (let n; (n = readSync(fd, chunk, 0, chunk.length, null)) > 0;) lib.add_chunk(chunk.subarray(0, n));
  closeSync(fd);
  const kept = lib.finish();
  const hits = JSON.parse(lib.search_mgf(query, JSON.stringify({ pm_tolerance: 0.02, threshold: 0.7, min_matches: 3, top_k: 1000 })));
  appendFileSync(opt.out, hits.map((h) => cols.map((c) => h[c]).join("\t")).join("\n") + (hits.length ? "\n" : ""));
  lib.free();
  console.log(`${basename(path)}: ${kept} spectra, ${hits.length} hits, ${((Date.now() - t0) / 1000).toFixed(1)} s`);
}

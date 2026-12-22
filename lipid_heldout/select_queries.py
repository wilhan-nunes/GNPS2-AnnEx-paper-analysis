"""Select the held-out lipid queries (rules: protocol.md). Local libraries only; no search is run here.

Run: python -I -B select_queries.py. Writes queries.mgf (for upload), queries.tsv (truth and metadata), selection_summary.txt.
"""
import csv, hashlib, random, re, sys, collections
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "perturbation_pilot"))
from common import LIBS, read_mgf, clean, structure, PROTON
from rdkit import Chem

HERE = Path(__file__).resolve().parent
SEED, PER_CELL, TOTAL, MIN_PEAKS, PPM = 20261209, 40, 400, 6, 15
FAMILY = {"MASSBANK": "MassBank+MoNA", "MONA": "MassBank+MoNA", "GNPS-NIST14-MATCHES": "NIST14-MATCHES", "GNPS-LIBRARY": "GNPS-LIBRARY", "GNPS-IOBA-NHC": "IOBA-NHC"}
ADDUCTS = {"[M+H]+": PROTON, "[M+NH4]+": 18.033823, "[M+Na]+": 22.989218}
PAT = {"glycerophospholipid": "P(=O)(O)(O)OC", "sphingolipid": "[NX3][CH]([CH2]O)[CH](O)", "glyceride": "[CH2](OC(=O))[CH](O*)[CH2]",
       "acylcarnitine": "C[N+](C)(C)CC(CC(=O)[O-,OH])OC(=O)", "fatty acid": "[CX3](=O)[OX2H1,OX1-]"}
PAT = {k: Chem.MolFromSmarts(v) for k, v in PAT.items()}
MIN_CHAIN = 12


def longest_chain(m):
    """Length (atoms) of the longest path through non-ring carbons, any bond order; includes polyunsaturated chains."""
    nodes = {a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 6 and not a.IsInRing()}
    adj = {i: [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in nodes] for i in nodes}
    def far(start):
        seen, order, prev = {start: 1}, [start], {}
        for u in order:
            for v in adj[u]:
                if v not in seen: seen[v] = seen[u] + 1; order.append(v)
        last = order[-1]; return last, seen[last]
    best, done = 0, set()
    for i in nodes:
        if i in done: continue
        a, _ = far(i); b, d = far(a); best = max(best, d)
        comp, stack = set(), [i]
        while stack:
            u = stack.pop()
            if u in comp: continue
            comp.add(u); stack += adj[u]
        done |= comp
    return best
CHAIN_NAME = re.compile(r"\d+:\d+(\([^)]*\))?\)?[/_-]\d+:\d+|[a-z]+oyl-\d?-?[a-z]+oyl|\d-\([^)]*\)-sn", re.I)

# pilot compounds (development tier) are excluded
pilot = set()
for r in csv.DictReader(open(HERE.parent / "perturbation_pilot/results/queries.tsv"), delimiter="\t"):
    if r["arm"] == "lipid": pilot.add(r["key"])

cands = collections.defaultdict(list)  # (family, key) -> spectra
n_seen = collections.Counter()
for lib, fam in FAMILY.items():
    for head, peaks in read_mgf(LIBS / f"{lib}.mgf", peaks=True):
        if clean(head.get("IONMODE")).lower() != "positive" or head.get("CHARGE") not in ("1", "1+"): continue
        smi, inc = clean(head.get("SMILES")), clean(head.get("INCHI"))
        if not smi and not inc.startswith("InChI="): continue
        if len(peaks) < MIN_PEAKS: continue
        m = Chem.MolFromSmiles(smi) if smi else Chem.MolFromInchi(inc)
        if m is None or longest_chain(m) < MIN_CHAIN: continue
        cls = next((n for n, p in PAT.items() if m.HasSubstructMatch(p)), "")
        if not cls: continue
        st = structure(smi, inc)
        if st is None or st[0] in pilot: continue
        try: pm = float(head["PEPMASS"])
        except (KeyError, ValueError): continue
        adduct = next((a for a, d in ADDUCTS.items() if abs(pm - (st[2] + d)) / pm * 1e6 <= PPM), None)
        if adduct is None: continue
        name = clean(head.get("NAME"))
        cands[(fam, st[0])].append(dict(lib=lib, fam=fam, spectrum_id=clean(head.get("SPECTRUMID")), name=name, key=st[0], formula=st[1], cls=cls,
                                         smiles=smi or inc, pepmass=pm, adduct=adduct, peaks=peaks, chain_resolved=bool(CHAIN_NAME.search(name))))
rng = random.Random(SEED)
chosen = []
for (fam, key), spectra in sorted(cands.items()):
    chosen.append(rng.choice(sorted(spectra, key=lambda s: s["spectrum_id"])))
cells = collections.defaultdict(list)
for s in chosen: cells[(s["fam"], s["cls"])].append(s)
final = []
for cell, l in sorted(cells.items()):
    rng.shuffle(l); final += l[:PER_CELL]
rng.shuffle(final)
if len(final) > TOTAL: final = final[:TOTAL]
final.sort(key=lambda s: (s["fam"], s["cls"], s["key"]))
with open(HERE / "queries.mgf", "w") as f:
    for i, s in enumerate(final, 1):
        f.write(f"BEGIN IONS\nSCANS={i}\nTITLE=query_{i}\nPEPMASS={s['pepmass']}\nCHARGE=1+\nMSLEVEL=2\n")
        f.writelines(f"{mz} {it}\n" for mz, it in s["peaks"]); f.write("END IONS\n")
with open(HERE / "queries.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["query", "source_library", "source_family", "spectrum_id", "name", "class", "chain_resolved", "planar_key", "formula", "adduct", "precursor_mz", "n_peaks", "smiles"])
    for i, s in enumerate(final, 1):
        w.writerow([i, s["lib"], s["fam"], s["spectrum_id"], s["name"], s["cls"], int(s["chain_resolved"]), s["key"], s["formula"], s["adduct"], s["pepmass"], len(s["peaks"]), s["smiles"]])
out = [f"candidate planar structures (family x structure): {len(cands)}; pilot structures excluded: {len(pilot)}",
       f"selected queries: {len(final)}; unique planar structures: {len({s['key'] for s in final})}; chain-resolved names: {sum(s['chain_resolved'] for s in final)}",
       "by family: " + str(dict(collections.Counter(s['fam'] for s in final))),
       "by class: " + str(dict(collections.Counter(s['cls'] for s in final))),
       "by adduct: " + str(dict(collections.Counter(s['adduct'] for s in final))),
       "max family share: %.2f" % (max(collections.Counter(s['fam'] for s in final).values()) / max(len(final), 1)),
       "queries.mgf sha256: " + hashlib.sha256((HERE / "queries.mgf").read_bytes()).hexdigest(),
       "queries.tsv sha256: " + hashlib.sha256((HERE / "queries.tsv").read_bytes()).hexdigest()]
(HERE / "selection_summary.txt").write_text("\n".join(out) + "\n"); print("\n".join(out))

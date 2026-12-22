"""Descriptive count (headers only, no search, no scoring): structure-bearing lipid spectra per local positive-mode library."""
import collections, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "perturbation_pilot"))
from common import LIBS, read_mgf, clean
from rdkit import Chem

PAT = {"glycerophospholipid": "P(=O)(O)(O)OC", "sphingolipid": "[NX3][CH]([CH2]O)[CH](O)", "glyceride": "[CH2](OC(=O))[CH](O*)[CH2]",
       "acylcarnitine": "C[N+](C)(C)CC(CC(=O)[O-,OH])OC(=O)", "fatty acid": "[CX3](=O)[OX2H1,OX1-]"}
PAT = {k: Chem.MolFromSmarts(v) for k, v in PAT.items()}
CHAIN = Chem.MolFromSmarts("[CH2][CH2][CH2][CH2][CH2][CH2][CH2][CH2]")
cache = {}
def lipid_class(smiles, inchi):
    k = (smiles, inchi)
    if k in cache: return cache[k]
    m = Chem.MolFromSmiles(smiles) if smiles else (Chem.MolFromInchi(inchi) if inchi.startswith("InChI=") else None)
    c = ""
    if m is not None and m.HasSubstructMatch(CHAIN):
        c = next((n for n, p in PAT.items() if m.HasSubstructMatch(p)), "other long-chain")
    cache[k] = c
    return c

rows = []
for f in sorted(LIBS.glob("*.mgf")):
    n_all = n_struct = 0
    cls, comp = collections.Counter(), collections.defaultdict(set)
    for head, _ in read_mgf(f, peaks=False):
        n_all += 1
        smi, inc = clean(head.get("SMILES")), clean(head.get("INCHI"))
        if not smi and not inc.startswith("InChI="): continue
        n_struct += 1
        c = lipid_class(smi, inc)
        if c and c != "other long-chain":
            cls[c] += 1
            comp[c].add(clean(head.get("INCHIAUX")) or smi)
    print(f"{f.name:34} spectra {n_all:8} with structure {n_struct:8} | lipid (positive-mode files): {sum(cls.values()):6} spectra, {sum(len(v) for v in comp.values()):5} compounds | " + ", ".join(f"{k} {v}" for k, v in cls.most_common()), flush=True)

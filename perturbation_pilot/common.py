"""Shared helpers for the perturbation pilot."""
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
DATA, LIBS, RESULTS = HERE / "data", HERE / "data" / "libraries", HERE / "results"
PROTON = 1.007276
SEED = 20261130
SOURCES = {"main": "BIRMINGHAM-UHPLC-MS-POS", "lipid": "GNPS-IOBA-NHC"}
TARGETS = ["MONA", "GNPS-LIBRARY", "BERKELEY-LAB", "MASSBANK", "MSNLIB-POSITIVE", "MCE-DRUG",
           "GNPS-NIST14-MATCHES", "GNPS-MSMLS", "PSU-MSMLS", "GNPS-EMBL-MCF", "RESPECT",
           "CMMC-FOOD-BIOMARKERS", "GNPS-N-ACYL-LIPIDS-MASSQL", "BMDMS-NP", "WINE-DB-ORBITRAP",
           "PNNL-LIPIDS-POSITIVE"]


def read_mgf(path, peaks=True):
    """Yield (header dict, [(mz, intensity)]) per spectrum."""
    head, pk = None, []
    with open(path, errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line == "BEGIN IONS":
                head, pk = {}, []
            elif line == "END IONS":
                if head is not None:
                    yield head, pk
                head = None
            elif head is None or not line:
                continue
            elif line[0].isdigit():
                if peaks:
                    p = line.split()
                    if len(p) >= 2:
                        pk.append((float(p[0]), float(p[1])))
            elif "=" in line:
                k, v = line.split("=", 1)
                head[k] = v


def clean(v):
    v = (v or "").strip()
    return "" if v.lower() in ("", "n/a", "na", "none", "nan") else v


@lru_cache(maxsize=None)
def structure(smiles, inchi=""):
    """(planar InChIKey first block, formula, exact mass) or None."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None and inchi.startswith("InChI="):
        mol = Chem.MolFromInchi(inchi)
    if mol is None:
        return None
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    key = Chem.MolToInchiKey(mol)
    if not key:
        return None
    from rdkit.Chem import Descriptors
    return key[:14], rdMolDescriptors.CalcMolFormula(mol), Descriptors.ExactMolWt(mol)

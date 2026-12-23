"""Merge the local positive-mode libraries, keeping positive-mode spectra near a query precursor and tagging the library.
Usage: prefilter_library.py <query_mz.csv> <out.mgf>"""
import bisect, csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "perturbation_pilot"))
from common import LIBS, read_mgf

feats = sorted(float(r["mzmed"]) for r in csv.DictReader(open(sys.argv[1])))
def near(p):
    i = bisect.bisect_left(feats, p - 0.02)
    return i < len(feats) and feats[i] <= p + 0.02

n = 0
with open(sys.argv[2], "w") as out:
    for f in sorted(LIBS.glob("*.mgf")):
        for head, pk in read_mgf(f):
            try:
                p = float(head["PEPMASS"].split()[0])
            except Exception:
                continue
            if head.get("IONMODE", "").lower() != "positive" or len(pk) < 3 or not near(p):
                continue
            out.write("BEGIN IONS\n")
            out.write(f"PEPMASS={p}\nlibrary_name={f.stem}\n")
            for k in ("NAME", "SMILES", "INCHI", "ADDUCT"):
                v = head.get(k, "").strip()
                if v and v.lower() not in ("n/a", "na", "none"):
                    out.write(f"{k}={v}\n")
            out.writelines(f"{m} {i}\n" for m, i in pk)
            out.write("END IONS\n\n")
            n += 1
print("library spectra kept", n)

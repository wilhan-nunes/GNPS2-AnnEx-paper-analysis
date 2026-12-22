"""Build spectrum-based decoys (Scheubert et al. 2017, Fig. 1c) for the positive glucuronide control spectra.
Rules: protocol.md. Usage: build_decoys.py pool | build_decoys.py decoys"""
import sys, hashlib, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "perturbation_pilot"))
from common import read_mgf, LIBS

HERE = Path(__file__).resolve().parent
PERT = HERE.parent / "perturbation"
PPM = 5e-6
SEED0, NREP, MAXTRY = 20261211, 10, 30
POOL = HERE / "pool.npz"


def build_pool():
    mz, sid, prec, npk = [], [], [], []
    n = 0
    for f in sorted(LIBS.glob("*.mgf")):
        k0 = n
        for head, pk in read_mgf(f):
            if head.get("IONMODE", "").lower() != "positive" or len(pk) < 3:
                continue
            try:
                p = float(head["PEPMASS"].split()[0])
            except Exception:
                continue
            a = np.array([x[0] for x in pk])
            mz.append(a); sid.append(np.full(len(a), n, np.int32)); prec.append(p); npk.append(len(a)); n += 1
        print(f.name, n - k0, flush=True)
    mz = np.concatenate(mz); sid = np.concatenate(sid)
    o = np.argsort(mz, kind="stable")
    off = np.concatenate([[0], np.cumsum(npk)])  # peaks per spectrum in original order
    np.savez(POOL, mz=mz[o], sid=sid[o], prec=np.array(prec), npk=np.array(npk))
    print("pool spectra", n, "peaks", len(mz))


def load_sources():
    smap = {}
    for line in open(PERT / "scan_map_pos.tsv").read().splitlines()[1:]:
        p = line.split("\t")
        smap[p[0]] = p[1]
    out = []
    for head, pk in read_mgf(PERT / "glucuronide_perturbed_pos.mgf"):
        if smap.get(head["SCANS"]) == "control":
            out.append((head, np.array(pk)))
    return out


class Pool:
    def __init__(self):
        z = np.load(POOL)
        self.mz, self.sid, self.prec, self.npk = z["mz"], z["sid"], z["prec"], z["npk"]
        self.sort_by_sid = np.argsort(self.sid, kind="stable")
        self.start = np.concatenate([[0], np.cumsum(np.bincount(self.sid, minlength=len(self.prec)))])

    def window(self, x):
        return np.searchsorted(self.mz, x * (1 - PPM)), np.searchsorted(self.mz, x * (1 + PPM), side="right")

    def draw_candidates(self, x, rng, k=5):
        lo, hi = self.window(x)
        if hi <= lo:
            return []
        sids = np.unique(self.sid[lo:hi])
        w = self.npk[sids].astype(float)
        c = np.cumsum(w)
        picks = np.searchsorted(c, rng.random(k) * c[-1], side="right")
        if len(sids) * 1.0 and w.sum() <= k:
            picks = np.arange(len(sids))
        out = []
        for s in sids[np.minimum(picks, len(sids) - 1)]:
            # uniform ion of the spectrum: use the peak list from the sorted arrays via sid mask (cached)
            out.append(self.random_ion(int(s), rng))
        return out

    def random_ion(self, s, rng):
        a, b = self.start[s], self.start[s + 1]
        return float(self.mz[self.sort_by_sid[a + rng.integers(b - a)]])

    def random_pool_ion(self, rng, maxmz):
        while True:
            x = float(self.mz[rng.integers(len(self.mz))])
            if x < maxmz:
                return x


def make_decoy(pool, prec, inten, rng, use_prec=True):
    n = len(inten)
    top = prec * (1 + PPM)
    ions, cand, restarts = [], [], 0

    def ok(x):
        return x <= top and all(abs(x - y) > PPM * max(x, y) for y in ions)

    if use_prec:  # precursor ion first, if the source has one
        ions.append(prec); cand += pool.draw_candidates(prec, rng)
    guard = 0
    while len(ions) < n and guard < 50000:
        guard += 1
        if not cand:
            cand = [pool.random_pool_ion(rng, top)]; restarts += 1
        x = cand.pop(rng.integers(len(cand)))
        if ok(x):
            ions.append(x); cand += pool.draw_candidates(x, rng)
    return np.array(sorted(ions)), restarts


def overlap(dec, other):
    if not len(other):
        return 0.0
    other = np.sort(other)
    i = np.clip(np.searchsorted(other, dec), 1, len(other) - 1)
    d = np.minimum(np.abs(other[i] - dec), np.abs(other[i - 1] - dec))
    return float(np.mean(d <= PPM * dec))


def main():
    pool = Pool()
    src = load_sources()
    print("sources", len(src), flush=True)
    rows, blocks, fails = [], [], 0
    scan = 0
    for rep in range(NREP):
        for head, pk in src:
            prec = float(head["PEPMASS"].split()[0])
            has_prec = bool(np.any(np.abs(pk[:, 0] - prec) / prec <= 1e-5))
            first_fail = None
            for tr in range(MAXTRY):
                rng = np.random.default_rng([SEED0 + rep, int(head["SCANS"]), tr])
                n = len(pk)
                ions, restarts = make_decoy(pool, prec, pk[:, 1], rng, use_prec=has_prec)
                near = np.where(np.abs(pool.prec - prec) <= 0.01)[0]
                ov_src, ov_pool, fail = 0.0, 0.0, None
                if len(ions) < n:
                    fail = "short"
                else:
                    ov_src = overlap(ions, pk[:, 0])
                    ov_pool = pool_overlap(pool, ions, near)
                    fail = "source" if ov_src > 0.5 else ("pool" if ov_pool > 0.5 else None)
                if fail is None:
                    break
                if first_fail is None:
                    first_fail = fail
            fails += first_fail is not None
            scan += 1
            inten = rng.permutation(pk[:, 1])
            blocks.append((scan, head["TITLE"], prec, ions, inten))
            rows.append((scan, rep, head["SCANS"], head["TITLE"], prec, len(ions), restarts, round(ov_src, 3), round(ov_pool, 3), tr, first_fail or ""))
        print("replicate", rep, "first-try failures so far", fails, flush=True)
    with open(HERE / "decoys_pos.mgf", "w") as fh:
        for scan, title, prec, ions, inten in blocks:
            fh.write(f"BEGIN IONS\nTITLE=decoy_{scan}_{title}\nSCANS={scan}\nPEPMASS={prec:.5f}\nCHARGE=1+\nMSLEVEL=2\n")
            fh.writelines(f"{x:.4f} {i:.1f}\n" for x, i in zip(ions, inten))
            fh.write("END IONS\n\n")
    with open(HERE / "decoy_map.tsv", "w") as fh:
        fh.write("scan\treplicate\tsource_scan\tsource_title\tprecursor_mz\tn_ions\trestarts\tmax_overlap_source\tmax_overlap_pool\ttries\tfirst_try_failure\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print("decoys", len(blocks), "first-try failures", fails, f"({100*fails/len(blocks):.1f}%)")
    print("md5", hashlib.md5(open(HERE / "decoys_pos.mgf", "rb").read()).hexdigest())


def pool_overlap(pool, ions, near):
    best = 0.0
    for s in near:
        a, b = pool.start[s], pool.start[s + 1]
        other = np.sort(pool.mz[pool.sort_by_sid[a:b]])
        best = max(best, overlap(ions, other))
    return best


if __name__ == "__main__":
    build_pool() if sys.argv[1] == "pool" else main()

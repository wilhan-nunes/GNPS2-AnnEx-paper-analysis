# Decoy spectra test (positive mode, glucuronide set)

Rules, deviations and results are in `protocol.md`. In short, the library search returned no hits for the 4,680 decoys at
cosine >= 0.5 and at least 4 matched peaks, so no evidence labels were analysed. The local cosine check did not pass its
calibration and is not used as evidence.

## Files not in the repository
- `pool.npz` (578 MB): peak pool built from the library spectra. Regenerate it with `python build_decoys.py pool`.
- The library MGF files it is built from, expected in `../../perturbation_pilot/data/libraries/`. Their SHA-256 checksums
  are in `../../perturbation_pilot/results/library_checksums.txt`.

## Order of steps
1. `python build_decoys.py pool`
2. `python build_decoys.py decoys` writes `decoys_pos.mgf` and `decoy_map.tsv` (both included).
3. Everything Bagel library search of `decoys_pos.mgf` on GNPS2 (job ID in `protocol.md`).
4. `python fetch.py` downloads the hits.

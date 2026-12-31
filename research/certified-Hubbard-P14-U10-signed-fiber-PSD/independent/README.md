# Independent signed spectator-fiber proof replay
Original author full manifest SHA293bdcd287b25fb87bce4ce7cdfdf43ff9511cf434b7c7521f6f3520a406adf7, preserved. Actual author factor binary (65MB, 146 × 57,640 signed little-endian int64) is indispensable proof input and not reproducible by numerical factor regeneration for audit. Restore **factors-i64le.bin** from the separate frozen author archive into the included sibling author directory. Verify its exact SHA in author SHA256SUMS before replay. Compact archive contains all remaining independent replay inputs, source, old author provenance, exact full residual row outputs, independent score and per-factor/row-block hashes. Original raw peer q/X/map/reps are locally retained but omitted here; regenerate exactly from included q.txt/source.json. Original compiler binary and log retained.
 
Linux little-endian x86_64 with NumPy/SciPy, g++ and libgmpxx/libgmp. From included peer directory, run:
```
sha256sum -c FINAL.sha256
sha256sum -c PRELOCK.sha256
(cd ../hubbard_p14_u10_signed_fiber_psd_author && grep -E '  (q.txt|source.json|factors-i64le.bin)$' SHA256SUMS | sha256sum -c -)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prepare.py
g++ -O3 alternate.cpp -lgmpxx -lgmp -o alternate-rebuilt
./alternate-rebuilt
grep '  peer-' PRECOMPARE.sha256 | sha256sum -c -
```
Factor and residual-row block SHA table is arranged by spin and spectator in fixed order, factors 461120 bytes per block, residual output exactly1001 newline rows per block. Full independent source verifies all literal signs, symmetry, exact complete Gram and directed positivity of all146×1001 rows. It consumes fixed authors' integers and never reruns numerical factor construction. Original PRECOMPARE hashes regenerated q/X/map/reps and all independent raw proof outputs; original build/log not expected identical on other machines. The old parent manifests and explicit author archive pointer retain proof provenance. This package is not a substitute for preserving the frozen factor file.

# Direct shared orbit potential independent reproducibility package
Original frozen author full manifest SHA6c04c02c766b35e65b4d0f00c0866859a835309cd78983887c6645daf3a4223b, preserved. Original peer full final manifest SHA6012bacb43fdad6ea9829f3662597889f396d3b4031f06d090b490a474bb8c22, original precompare SHA2ec45f07d70285f1197453d53732b506fe7a6c95b9d66b4f62eed4c9ba9751a7. Author indispensable external frozen inputs: factors-i64le.bin (67,323,520 bytes, SHA78ce0d02a19a60965620dc1c84b8b07bfc8b2e00a24825730c2be58b4e63b8f8) and round01-raw-vectors.f64le through round08-raw-vectors.f64le (1,169,168 bytes each), SHA256 pinned by both SHA256SUMS and V-FROZEN.sha256. Restore these exact files from separate frozen author archive into included sibling author directory; do not numerically regenerate eigensolver vectors or factors. All native vector label metadata, final estimates, source/q, exact parent tables and original manifests/receipts included. 

Compact package preserves independent exact checker sources and original executable, all rational score and exact full residual rows, per-factor block hashes and every round's deterministic output SHA via original PRECOMPARE manifest. Large derived q/X, maps, rational diagonal/midpoint tables, round density/V arrays are omitted but retained in original local peer worktree; replay regenerates every byte. Numerical optimization raw vectors are **not** deterministically regenerable and must be supplied separately; original author label files included. All original manifests unchanged. Omitted deterministic author files may be restored from author archive, but are not required by the independent checker. Original author full V-FROZEN and TARGETS manifests include omitted outputs on purpose.

Linux little-endian x86_64, Python NumPy/SciPy, g++ and GMP. From included peer directory:
```
sha256sum -c FINAL.sha256
sha256sum -c PRELOCK.sha256
(cd ../hubbard_p14_u10_direct_potential_author && grep -E '  (q.txt|source.json|estimates.json|factors-i64le.bin|round[0-9]+-raw-vectors.f64le|round[0-9]+-labels.jsonl|parent-.*)$' SHA256SUMS | sha256sum -c -)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python prepare.py
g++ -O3 alternate.cpp -lgmpxx -lgmp -o alternate-rebuilt
./alternate-rebuilt structure
python potential.py
python optimize_replay.py
python proposals.py
./alternate-rebuilt
python independent_score.py
grep -E '  (peer-|independent-score.json)' PRECOMPARE.sha256 | sha256sum -c -
```
Original compiler binary and original runtime log remain archived; rebuilt executable/time may differ. Full deterministic numeric outputs must hash exactly. All eight native vector records validated against independently reconstructed input midpoints and labels, then independent replay computes same normalized densities/weights/updates. Final signed exact Gram proof consumes frozen factor bytes only. Per-factor hashes fixed order spin,spectator,target; 461120 bytes factor per block and 1001 newline residual rows per block. No numerical eigensolve or factor construction is rerun. Retained physical interval [−9.995511888819,−9.945093959690]t, direct potential candidate lower gain −2999/524288 (NONWIN). This archive is not sufficient without the listed frozen author factor and raw vector inputs.

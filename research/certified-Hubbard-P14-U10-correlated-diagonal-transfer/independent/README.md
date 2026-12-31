# Correlated diagonal transfer independent reproducibility
Original author full manifest aa2dec23ba880357468083b9452486106388781f459d5773f51079b7e132cd64 preserved. Essential separate frozen author factor input factors-i64le.bin (67,323,520 bytes SHA9aba8f245f383f58fd8c817edd92a1016d4010b98d7a969ffba6661187bb39e4). Restore from author frozen archive into included sibling author directory. Do not regenerate numerical factors. Parent exact adaptive acceptance and source, q, native estimates included/pinned. All other required inputs included; derived large q/X/map and modified diagonal/midpoint arrays omitted but remain local and regenerate exactly, all original hashes retained. Independent exact rows all included; original archive manifests preserved.

Linux x86_64 little endian Python NumPy/SciPy, g++, libgmpxx/libgmp. From included peer directory:
```
sha256sum -c FINAL.sha256
sha256sum -c PRELOCK.sha256
(cd ../hubbard_p14_u10_correlated_diagonal_transfer_author && grep -E '  (q.txt|source.json|estimates.json|parent-adaptive-SHA256SUMS|parent-accepted.tsv|parent-adaptive-result.json|factors-i64le.bin)$' SHA256SUMS | sha256sum -c -)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python prepare.py
g++ -O3 alternate.cpp -lgmpxx -lgmp -o alternate-rebuilt
./alternate-rebuilt structure
python potential.py
python proposals.py
./alternate-rebuilt
python independent_score.py
grep -E '  (peer-|independent-score.json)' PRECOMPARE.sha256 | sha256sum -c -
```
No eigensolve/factor construction rerun. Exact F and K diagonals rebuilt via independent rational arithmetic, all matrix SHA/target policy, exact full Gram and final bound. Check per-block hashes listed by spin,spectator,target; 461120 bytes factors and 1001 newline residual rows/block. Actual raw arrays must hash identically; rebuilt executable/runtime log may differ. Original author factor file is indispensable and this compact archive alone is not sufficient without it. Original author TARGETS manifest includes derived files omitted here, which are reconstructed in peer artifacts and checked via PRECOMPARE.

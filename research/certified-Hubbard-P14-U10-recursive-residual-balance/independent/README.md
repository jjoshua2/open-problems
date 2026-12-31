# Two-stage recursive residual balancing independent proof
Original frozen author full manifest SHA95f771fc4037fdaeda517048c35c449f8040b9dff346c2048116c0ee0e1c25ff. Essential separate A/factors-i64le.bin (67,323,520 bytes SHA1c932d6a9d2b94af7502a41f31e79c7c3982bdb3fa591cbc02ca1095e4180f3b) and B/factors-i64le.bin (same byte count, SHAef5f537e5b4e6733b6603b7303272ea2998539b794b1da54e02f8e4f990cff7c). Restore original frozen files from author archive into sibling author stage directories, verify SHA. Never numerically regenerate factors. Source/q/parent proof accepted tables/native estimates and all remaining replay inputs included. Full stage residual rows/per-block hashes and scores included; duplicate derived q/X/maps/diags omitted and regenerate exactly. Original full manifests unchanged, original raw evidence remains local.

Linux little-endian x86_64 Python NumPy/SciPy and g++ GMP. From included peer directory:
```
sha256sum -c FINAL.sha256
sha256sum -c PRELOCK.sha256
(cd ../hubbard_p14_u10_recursive_residual_balance_author && grep -E '  (q.txt|source.json|parent-correlated-SHA256SUMS|parent-correlated-accepted.tsv|parent-correlated-result.json|parent-adaptive-accepted.tsv|parent-adaptive-result.json|A/estimates.json|B/estimates.json|A/factors-i64le.bin|B/factors-i64le.bin)$' SHA256SUMS | sha256sum -c -)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python prepare.py
g++ -O3 alternate.cpp -lgmpxx -lgmp -o alternate-rebuilt
for s in A B; do
 (cd "$s"; ln -sf ../peer-q.i64 peer-q.i64; ln -sf ../peer-X.i64 peer-X.i64; ../alternate-rebuilt structure; python ../potential.py; python ../proposals.py; ../alternate-rebuilt; python ../independent_score.py; sha256sum -c PRECOMPARE.sha256)
done
```
Stage B potential reads independently verified stage A raw accepted table and score and checks g1>=.001. Independent per-stage manifests frozen prior to next stage, use them to reproduce all arrays and rational inequalities. Each stage block hashes fixed order spin,spectator,tick, factor length461120 bytes and residual block1001 newline rows. No numerical estimate/factor rerun. Full final independent result derived from exact two completed stages (sum gains1973/131072); original peer PRECOMPARE includes old compiler/log with different runtime expectations. No third stage. Author resource receipts and gate evidence included. Essential frozen author factor dependencies are separate; this archive alone is insufficient without them.

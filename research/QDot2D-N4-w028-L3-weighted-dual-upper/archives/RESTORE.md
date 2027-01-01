# Complete lossless author and independent+comparison proof packages
Author archive SHA256 0562af839bc0d19fc543b303349168499c9a9c6fa55fdfc94623ef04ab07b777 (239254 bytes).
Peer plus cross archive, after concatenating both parts in numeric order, SHA256 650bc3dc9721584726a70797a4283348f7215f8ab17bc86361ff9284b9885e05 (776515 bytes). PARTS.sha256 covers both archive parts. Include all raw original prelocks, design and input manifests, failed read-only prelock receipt, Jacobi polynomials, exact arithmetic and independent crosscomparison; no target output omitted.

In a fresh directory containing distributable files:
```sh
sha256sum -c PARTS.sha256
cat peer-plus-cross.part000 peer-plus-cross.part001 > peer-plus-cross.tar.zst
mkdir QDot_N4_w028_L3_weighted_dual_author_fresh
tar --zstd -xf author.tar.zst -C QDot_N4_w028_L3_weighted_dual_author_fresh
tar --zstd -xf peer-plus-cross.tar.zst
(cd QDot_N4_w028_L3_weighted_dual_author_fresh && sha256sum -c FINAL.sha256)
(cd qdot_N4_dual_upper_peer_run && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c FINAL-INDEPENDENT.sha256)
(cd qdot_N4_dual_upper_cross_compare && sha256sum -c FINAL-COMPARISON.sha256 && python3 -B compare.py && sha256sum -c FINAL-COMPARISON.sha256)
```
The complete deterministic exact cross-comparison rewrites the identical CROSS.json in a disposable restored copy. Both capsules/parts independently verified byte-identical.

# Exact directed-hop factorial and chain bridge refinement

Independent PASS ([audit](INDEPENDENT_AUDIT.md)). New sufficient kBT/|t| spinful chain≥1.90, square≥5.45, cubic≥8.40; spinless chain≥1.35, square≥3.85, cubic≥5.95. Actual source 38 TDL (22 Hubbard square, 2 Holstein square, 11 HH chain, 3 spinless Holstein chain) and 2 finite chain controls only; no actual cubic row. Canonical and GC full onsite oscillators, exponential nonzero fixed-support species-charge correlations and fixed-relative-range pair-channel RDM nonextensiveness, zero limiting pure-charge equilibrium helicity. Not phase, true Tc, spin stiffness, general neutral correlation, transport, arbitrary growing relative coordinate pair channel, or finite-volume exact zero. Prior direct charge and pair / species vector proofs retained.

Source archive SHA256 74c1a28770ec4219dd4efbc87e7e6bb1b0db814aa50b10c8e5f2801abc916f4f, Git raw8b0c4021f627488170eae39e22a4c4f7e778af5d. Decode:
```sh
base64 -d proof.tar.gz.b64 > qmbl_hop_block_count.tar.gz
sha256sum qmbl_hop_block_count.tar.gz
tar -xzf qmbl_hop_block_count.tar.gz
cd qmbl_hop_block_count
sha256sum -c SHA256SUMS
g++ -O3 count.cpp -o count && ./count | cmp - count.log
python -B check.py
python -O -B check.py
```
Independent alt count `node audit_walks.js qmbl_hop_block_count/count.log`, alt rational thresholds `python -B audit_thresholds.py`, literal bridge `python -B audit_bridges.py`, pure winding `python -B audit_winding.py` from common extraction parent (copy scripts to parent if needed). Exact current/pin source list source_audit.json. All31 full weighted walk counts matched independent exact safe integer Number calculation, all1319 small-chain marked multisets and 118 genuine pure winding multisets passed, all40 source hashes. No new energy number.

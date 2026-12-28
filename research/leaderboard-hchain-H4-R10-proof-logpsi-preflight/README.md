# H4 R10 proof-derived logpsi adapter v1 — detached preflight

Source: literal official Hchain/chain_4_O_R10_none data blob 30002804c8b9b53995407a6ba335e55d616aa67d (4 all-electron open protons, 2+2 spin, R=10 bohr, basis none). Adapter API derived from public q17-hchain/state.py commit 25a82d9d972afb2943ea7c21c8d3d416fc306d4f blob 6835a37304fb90ac449fc7297fea1c7d2ee110ea. Proof formula and conservative exchange certificate pinned 69ff30254e78645141d828371207480878bf0ba0/research/hchain-full-dispersion/README.md. Prior PR #536 is in review and unchanged.

Files (detached Git blobs, no branch, ref or submission changed):
- state.py: 5f4f642f2426c80a2e2d1080e2c7c1940f6d41bf
- test_state.py: aeeca54a02775f9440ef3a13276e3024d6aacc7c
- hosted_replay.js: 5abbe31ab7720f81fa84379752bbcd0956211562
- hosted_receipt.json: fa8ff66acd718f59147f217ec24d9adab6bda671

The proof's assigned 1s product times additive dipole+mixed quadrupole polynomial has 55 configurations: identity and 6 site pairs × 9 Cartesian terms. Each configuration is a product of two 2x2 determinants with the appropriate replacement orbital on each site, in fixed columns [0,2] / [1,3]; expansion has exactly the four signed independent like-spin permutations. There is no ratio to the baseline determinant or nodal clipping, no scalar Jastrow, no spin projection, no tuning. Common positive row scale is removed exactly in logabs. Same-spin distances differ by at most 20 bohr, bounding scaled exponential factors. Exact node returns −inf logabs. Near-node cancellation cannot guarantee a stable relative error/sign arbitrarily close to the node. Nonzero signs checked wherever distinguishable; node phase convention irrelevant.

Hosted JS replay passed: 256 exact integer-polynomial checks (including 16 exact nodes), 1,200 geometrical checks (50 duplicates, 150 near duplicate, 1,000 ordinary), 1,148 resolved signed comparisons, 8.66e−14 max scale-normalized ordinary error, near-node max absolute error 9.06e−15, baseline absolute discrepancy 7.22e−15, exact antisymmetry checks. Near cancellation relative error can reach 2.99e−4; baseline relative error reaches 1 for nearly vanishing quantities. The independent local energy formula uses all assigned atomic kinetic Lp,Lq, all six Coulomb neutral pairs including nuclear repulsion, and exact signed full permutation sum; finite differences of the determinant replacement amplitude at 80 ordinary points agree within 3.33e−7 Ha. This is a physics consistency check not MC scoring. No electron-electron cusp term is added because that would change the proof state. Other-center orbitals mean we do not assert exact total nuclear cusp; actual verifier kinetic/continuity/decay/compression/antisym tests are pending.

Pending actual local JAX execution plus two independent full verifier runs. No claim that the adapter has passed them. Copy all four named files into one directory (blobs by exact SHA), retrieve source official instance JSON as instance.json, and run there on an approved independent CPU environment, not a benchmark treatment:
```sh
node hosted_replay.js
JAX_ENABLE_X64=1 python test_state.py instance.json
# test_state.py generates params.npz (fixed marker, no fitted data) and configs.npz
sha256sum state.py params.npz
export JAX_ENABLE_X64=1
python /path/pinned-verifier/op_verify.py logpsi-check --instance-file instance.json --state state.py:build --params params.npz --configs configs.npz
python /path/pinned-verifier/op_verify.py score --instance-file instance.json --state state.py:build --params params.npz --seed 11 --min-samples 1048576 --max-hours 4 --out score1.json
python /path/pinned-verifier/op_verify.py score --second --instance-file instance.json --state state.py:build --params params.npz --seed 12 --min-samples 1048576 --max-hours 4 --out score2.json
python /path/pinned-verifier/op_verify.py combine --instance-file instance.json score1.json score2.json --out combined.json
```
CLI flags checked against official verifier 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be (formerly used by #536). Use current compatible qualified verifier for actual submission, pin exact version and hashes, do not override sandbox unless trusted policy permits. Check every physics gate, precision, two independent seeds, score qualification, agreement, and exact reference. If these fail, diagnose before submission. The frozen certificate upper −2.000023204666509 Ha (−0.5000058011666273/atom) is lower than #536 center −0.5000021201320602/atom by 3.6810345671 µHa/atom; it is a mathematical upper on this actual antisymmetrized state, not a measured energy or deterministic subspace minimum. No leaderboard record claimed. Retain old #536 unchanged. A new submission requires public pinned code/checkpoint/hash/licence and qualifying own measurements in accordance with current rules. AI-prepared, not human-checked.

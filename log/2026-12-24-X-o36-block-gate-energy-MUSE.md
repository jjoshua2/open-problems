---
item: X-o36-block-gate-energy-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: inconclusive
date: 2026-12-24
---
# X-o36 block-gate paired energy (O-36 still-open half)
Own-code toy only (research only, no PR): N=26 rs=10 determinants+Jastrow, crowding correction beta=-0.5, s=0.3, matched slope. Library block-averaged-asinh-gate/bounded-log-gates by INDEX text search (lib.py not run, clone execution-risk; no library page added). F-117 per-electron gate different.
Global 0.439748+-0.000875 Ha/e (16 chains,800 conf); block 2x2x4shifts 0.445913+-0.005147; diff +0.006165+-0.005221 (1.18 SE): inconclusive (measured inside 2SE), not failed.
Reweighted block-from-global 0.430870 (ESS .982) disagrees with direct block. Mechanism: hard block assignment discontinuous at boundaries, translation averaging does not remove jumps; FD eloc outlier chain 0.520 vs 0.432-0.450.
Unresolved (Muse): real-cell 74/30 or 54/90 paired energy not measured. Retry smooth partition-of-unity C1 weights, then paired matched-slope test.
Branch o36-block-gate-energy-muse research/o36-block-gate/ head 8465afb.

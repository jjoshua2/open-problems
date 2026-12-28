---
item: X-hubbard-square50-21-8-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: failed
---

# Hubbard/square_50_P_21_8: FAILED (measured above listed), no PR

Mark approved all 3 batched cloned-code runs 2026-12-28, incl. verbatim
"Yes, go ahead processing and running that cloned code anyway: @88aecb7
hubbard-backflow build/train/measure tilted square_50 periodic 21+21 U8
closed-shell start extend geometry if needed + response fits @cb3a6b4,
square_50_P_21_8". Claimed X-hubbard-square50-21-8-approved-muse first
on research-index (f073a5d), tagged Muse / Muse Spark 1.3.
Listed -0.823276(32)/site (VAFQMC -41.1638(16) total).

## Geometry extension (new)
square_50 is the tilted cluster, edge vectors (7,1),(-1,7), not a
rectangle. Wrote run/geo50.py: sites sorted lexicographically (verifier
tj.tilted_square(7,1) order), nn/nbB (KB=37, rb=4)/dg tables by reduction
modulo the sublattice, classes tied by translations + spin flip (b by
displacement orbit under C4/reflection), singlet shapes by displacement
orbit, custom Resp50 (nbS/shS/ycl=0, propagators from tilted adjacency
spectrum). Engine reused from the 22_4 lane's built @88aecb7 extract;
tables borrowed from packaged 8x8_28_8, b/w/u/v mapped by displacement.

## Results (own sampling only, provisional)
- Starts (AF mean field, tables 8x8_28_8): m=0 -0.813446(1872),
  m=0.3 -0.816333(1242), m=0.5 -0.812598(1083). 21+21 closed shell
  confirmed (free shells cumulate 1,5,9,13,17,21).
- Pairfunction init from AF h was singular (NaN/huge eloc); Slater F
  init used instead. Pairtrain SR 40 steps, 128x8, lr1: plateau
  psi0 ~-0.8171 (feat E0 -0.817127). lr3 continuation destabilised
  (var/L 0.095), discarded.
- First response fit (2560 samples, reg0.3): CV gain -2412+-278 u/site;
  direct -0.820469+-1028, full-state feat mean -0.820517.
- Second response refit (iso=False): CV gain -560+-288 u/site;
  direct fit2 -0.820671+-692 var/L 0.0214.
Best ~2,600 u/site above listed (~3.8 sigma on direct error, drift
0.13). Recipe plateaus short, same shape as 14_4/22_4/25_4/4x16.

## Verifier blocker (scout miss)
Upstream verifier v1.14.3 (83528b6) does NOT support this cell:
instance.lattice_dims raises "square lattice with 50 sites" (square =
LxL only; tilted clusters exist only in tj.py). So no tiered upstream
score/--second is possible and no entry PR can be qualified, even if
a future state beats listed. Retry needs (a) verifier tilted-square
Hubbard support (reuse tj.tilted_square bonds; site order above), and
(b) a better psi0 (joint training incl. response / longer uncontended),
not more response rounds. No PR opened; old PRs untouched.
Artifacts: ~/workspace/qmbl-hubbard50-21-8-muse/run/
(geo50.py train50.py resp50.py train1.npz fit1.npz fit2.npz feat*.npz).

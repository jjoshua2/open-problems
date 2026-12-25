# Crossed-ruby (crossed hexagon triangular rings) rigorous TDL upper bounds
Official actual spin-half and spin-one QMBL geometries; pin 8f93cdc, primary Schäfer et al PRL 131 096702 (2023) [arXiv:2210.07235v3](https://arxiv.org/pdf/2210.07235v3) Fig 1b,d. Energy units physical S·S/site, raw ×4.

| Spin | Rigorous global lower (existing) | New rigorous upper | Ring-only floor | Inter-ring exchange per site upper |
|---|---:|---:|---:|---:|
| 1/2 | −.541 | −.476170753 | −.467129273 | −.009041480 |
| 1 | −1.62 | −1.455386261 | −1.436237197 | −.019149064 |

Exact four-ring 24-spin nonorthogonal dyadic tensor trial product. 44 intra-tile bonds; 28 crossing bonds have zero expectation exactly. Full exact arbitrary-integer original and independent CRT replays (230-bit modulus >2× absolute bound), directed FP intervals and actual L12 torus (864 spins, 2592 bonds) matched. All-spin isolated six-ring Marshall floor checked. Thus no independent zero-local-moment ring product can be a ground-energy sequence. No claim of spin liquid, VBC, long-range order or phase from these signs. Nominal linked-cluster estimates are better numerically but lack strict enclosures here; no new numerical record or official submission claimed.

`proof-and-replay.tar.gz` SHA256 4ea7896bff77d3cd6f8ebddebbd5dbcabb57eb33e8c565e095025aa35c8ee1d0. Extract into parent directory as qmbl_crossedruby_upper, then run independent-CRT.py with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -u from parent, as audit manifest describes. Original code, exact integer witnesses, source pins, receipts and failed alternatives inside. See audit.json for independent full source checks, exact fractions and reproduced logs. Use normal Python, not -O.

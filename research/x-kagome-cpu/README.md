# X-kagome-cpu checkpoint, 2026-12-26 21:39 ET

Periodic kagome Heisenberg, S.S units per site. Own direct sampling (not a verifier run). `Heisenberg/kagome-6x6_108_P` was not touched.

Bonds of `pair.kagome` match the pinned verifier `frustrated_cluster` on 12, 192, 300, 768 and 1200 sites.
Local energy of the C++ pair state on all 692 nonsingular Sz=0 configurations of kagome 2x2 matches an independent determinant evaluation to 1.1e-14, once the site-order sign (-1)^(sum of up-site indices) is included. Exact variational energy of that Dirac state on 12 sites: -0.430661 per site.

Dirac state: U(1), 0 flux in triangles, pi in hexagons, boundary signs ax=+1, ay=-1 (closed shell on 8, 10, 16, 20).

## Heisenberg/kagome-20x20_1200_P, listed -0.4287177

Dirac host: -0.428860(221), seed of the host sample 21, 8 chains.
First-order local-energy factor, t=0.2, m=-514.6324179808835, q=504.78484844802495, direct sampling of psi F:

| seed | start | samples | E/N | SE (chain means) | Hill (top 2%) |
|---|---|---:|---:|---:|---:|
| 11 | start20_s11 | 320 | -0.432165 | 0.000224 | 1.53 |
| 22 | start20_s22 | 320 | -0.432448 | 0.000345 | 1.48 |

Both seeds are more than 3 SE below the listed value (about 15 SE and 11 SE), but the Hill index is below 2, so the chain-mean SE is not fully reliable. All 8 chain means of each seed lie between -0.43113 and -0.43434, still below -0.42872.
Short scan, seed 11, 160 samples: t=0.15 -0.431454(163) Hill 1.73; t=0.20 -0.432234(298) Hill 1.72; t=0.25 -0.431635(260) Hill 1.80; t=0.30 -0.431340(487) Hill 2.68.

Not packaged. No probe or logpsi-check.

## Heisenberg/kagome-8x8_192_P, listed -0.436252

Dirac host: -0.428710(279).
First order, seed 11, 960 samples: t=0.15 -0.432253(182); t=0.20 -0.432797(184); t=0.25 -0.433363(175); t=0.30 -0.433441(228); t=0.35 -0.433451(194); t=0.40 -0.434316(301).
Second order, best seen: t=0.45, s=0.02, seed 22, 480 samples: -0.435236(248), Hill 2.73. Other second-order points are higher. Polynomial-branch weight 0.5 did not improve this (best about -0.4344).
Not below the listed value. C3 sum of rotated copies not implemented.

## Heisenberg/kagome-10x10_300_P, listed -0.435947

Dirac host: -0.429039(296).
First order, seed 11, 240 samples: t=0.2 -0.433311(243) Hill 2.93; t=0.3 -0.433307(245); t=0.4 -0.434065(670) Hill 2.36.
Not below the listed value. Second order not run.

## Heisenberg/kagome-16x16_768_P, listed -0.435210

Dirac host: -0.428718(286).
First order, seed 11, 160 samples: t=0.2 -0.432765(527) Hill 1.96; t=0.3 -0.432457(548); t=0.4 -0.432095(875).
Not below the listed value. Second order not run.

## Next step

Package the 1200-site first-order state (t=0.2) as libfast.so + state.bin using `code/fast_first_order.cpp`, run research-stable 2.4 probe and logpsi-check when no other op_verify holds the lock, and repeat the two seeds longer because Hill < 2. For 192, add the C3 sum and a second-order direct run; for 300 and 768, try second order plus C3.

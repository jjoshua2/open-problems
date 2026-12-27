# X-heis-kagome-shuriken-ech

Energies per site, S.S units (H = sum S_i.S_j). Own direct sampling, not a verifier score.

## Scout

| Row | Verifier support | Status |
|---|---|---|
| Heisenberg/shuriken_384_P | supported (bundled instance) | targeted; earlier claim X-pyrochlore-shuriken paused and marked it free to take; no open upstream PR |
| Heisenberg/shuriken_216_P | supported | excluded: open upstream PR #343 |
| Heisenberg/shuriken_96_P | supported | excluded: reserved, open PRs #246 and #247 |
| Heisenberg/edge-centered-honeycomb-4x4_80_P, 6x6_180_P, 8x8_320_P | unsupported lattice | excluded: each has an exact row (solved) |
| Heisenberg/kagome-10x10_300_P, 12x12_432_P, 14x14_588_P | supported | not taken: inside open claim X-kagome-cpu |

## Heisenberg/shuriken_384_P, listed -0.4371289 (sigma 0.0001)

Host: the projected pair state of X-pyrochlore-shuriken carried from 216 sites (prior data shuriken_8x8_from216.npz). Short host sample, seed 11, 24 samples: -0.436699(380).

One Lanczos step, F = 1 - t (E_L - m), m = -167.6493149244315, stored as the switched factor with q = 1e-8. Short scan, seed 11, 320 samples: t=0.10 -0.438172(146) Hill 2.10; t=0.15 -0.438219(142) Hill 2.91; t=0.20 -0.438657(109) Hill 2.90; t=0.30 -0.438613(188) Hill 2.09. Switched factor t=0.2: -0.438469(156) Hill 2.35.

Longer runs, t = 0.2, 32 chains, 1920 samples each:

| seed | E/N | SE (chain means) | Hill (k = sqrt(n)) | gap below listed |
|---|---:|---:|---:|---:|
| 11 | -0.438502 | 0.000102 | 2.31 | 13.5 SE |
| 22 | -0.438517 | 0.000109 | 2.51 | 12.7 SE |

Both pass > 3 SE below listed on two seeds with Hill > 2.2. 31 of 32 and 32 of 32 chain means are below the listed value.

Packaged in entry/shuriken_384_P. JAX state.py vs libfast.so on 16 equilibrated configurations: max |d log psi| 2.3e-13, no phase differences. Fresh libstate: 2.6e-13. Walk of 80 exchanges, one configuration per call: median 1.7e-12, max 1.9e-10, no phase differences. Packaging peak RSS 426 MB.

Convention check on shuriken_24_P: bonds of the cluster builder equal the verifier's 48 bonds. Host and dressed (switched and Lanczos) local energies from the sampling library agree with independent determinants and bond ratios to 3e-12. The first exact-diagonalisation script exceeded the memory limit (peak about 3.8 GB) because it compared the wrong probe column; it was replaced by this check (peak 34 MB).

research-stable 2.6 probe, logpsi-check and score (--host-chunk 256 --seed 1 --min-samples 8192) queued behind /tmp/op_verify.lock by entry/shuriken_384_P/verify_shuriken384.sh.

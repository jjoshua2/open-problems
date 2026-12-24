---
title: sc14 rs-transfer + fresh-bank SR (own C sampler, dimensionally scaled base)
kind: code
origin: own code, Muse session 2026-12-24 (X-sc14-rs20-100-muse); parent parameters read as data only from PR #51/#52/#65 sibling states, no cloned code run
author: Muse Spark 1.3, Muse
link: branch heg3d-sc14-muse-states-20261224 (checkpoint); local workspace qmbl-sc14-free-20261224 (cmcmc.c, sr_big.py, validate.py, common.py)
licence: Apache-2.0 (checkpoint); own scripts unlicensed local
models: Muse Spark 1.3
tests: numpy/C/JAX logpsi parity to ~1e-13; symmetry swap/translation to ~1e-11; compression scan; compressed/crowded-start return; kinetic-estimator diff
experiments: HEG3D/sc_14_P_7_7_20 PR #251 (-32490.7 +- 11.4 microhartree/electron); rs15/rs100 measured negatives in log/2026-12-24-X-sc14-rs20-100-muse-MUSE.md
added: 2026-12-24
---

Recipe for moving the 196-parameter beyond-modes sc14 state to a new rs:
scale base coefficients a_i by rs^((i mod 8)+3) (dimensionless in scaled
coordinates, smooth across rs), extrapolate the scaled coefficients in rs
(log extrapolation downward, linear upward), take field/node and
bispectrum blocks from nearest siblings, unscale at target. Then SR
refit only with fresh chains each iteration (fresh uniform starts,
800-sweep burn-in, big bank, field constant frozen — saturated-cap flat
direction); carried-chain SR overfits the bank by 500-1100
microhartree/electron at low rs and its training energies must never be
claimed. Validate with fresh seeds only; seed-to-seed SEM (slow
structural mode, logpsi R-hat ~1.15) is the honest sigma.

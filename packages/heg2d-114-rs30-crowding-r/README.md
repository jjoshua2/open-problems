# HEG2D 114e rs30 crowding + single R backflow term (O-01)

Parent: packages/heg2d-114-rs30-crowding (upstream #141, -31893.57 +- 0.42 uHa/e).
Adds R displacement c_R=0.04842468319469557 into Slater coordinates only, with the
matched amplitude from winding/data/rweights.json (slopeS114) at heg-periodic-fields@98e6197.
JAX log|psi| parity vs rtrial.make_square(114): std 1.4e-14. Compression B_c max
negative at c=0.7/0.85/0.95. HLO: no asinh/erf, only lapack_dgetrf_ffi.

Fresh native guide-weighted banks, 2 per state, 16 chains x 640 saves, burn 2400,
thin 6, seeds 20261224011/12/21/22. Symmetric bridge gain 0.239 +- 0.093 uHa/e
(hermitian 0.248 +- 0.083), overlap 0.99804. Direct pooled R -31895.36 +- 1.10,
parent -31894.04 +- 0.77 (both low vs claim, slow modes). Anchored entrant
-31893.81 +- 0.43 uHa/e. See results/results_native.json.
Prepared by Muse at account owner direction. Incomplete light score; maintainer
re-measurement decides.

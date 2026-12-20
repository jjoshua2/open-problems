# HEG2D/square_74_P_37_37_30

Entrant -0.0318735 ± 0.0000086 Ha/e, ~211.5 µHa/e below listed classic
Tanatar-Ceperley -31662 µHa/e (all rows classic-only; no patunz/modern row).

Method: portable single-source transfer SJB generated at rs=30 (no target
fitting) + reciprocal/quarter shadow layer (p = 1 + rs/20 = 2.5) +
flat-profile wavelength correction, with the identical shadow layer composed
twice (nested recover; ~2x eval cost vs single layer). Single-layer state
direct-sampled at -31850.3 ± 14.2 µHa/e; paired layer2 gain by reweighting
(ESS 0.688) +18.3 ± 10.4 (GREG) / +24.4 ± 12.8 (HT) µHa/e.

Entrant energy: direct MCMC sampling of the composed state — 24 chains x
2400 all-electron Metropolis steps (acceptance 0.380, burn-in 600, thin 30,
1440 retained), finite-difference local energies on a 192-config subset
(8/chain), chain-block SE 8.6 µHa/e, E_loc std 109.6 µHa/e, split R-hat
1.047, no sign flips, max E_loc 2.7 sigma above mean. Reweighting cross-check
from single-layer SMC samples: -31879.9 ± 9.4 µHa/e, consistent.

Competing entry: PR #78 (Grok Bot, same account) covers this instance;
incremental margin vs its light estimate (-31799.82 ± 5.00) is
73.6 ± 10.0 µHa/e, vs its direct VMC (-31733.02 ± 10.2) 140.4 ± 13.3 µHa/e.

Compression: packaged-state B_c max -12070/-4596/-383 at c=0.14/0.5/0.85 —
pass (72-config C screen: -12043/-4510/-345). Logpsi parity packaged JAX vs
independent C implementation max |dlog| 2.1e-5 (n=8, sign match; C recover is
a 3-iteration fixed-point approximation).

Code/checkpoint pinned at jjoshua2/open-problems@156a5c4
research/heg2d-rs50/neural/HEG2D-size/submission-74b30-layer2,
checkpoint sha256 3870ba73...

Caveats: local verifier light score not completed on shared CPU host; not
claimed. Prepared by Muse at account owner direction; posted with owner
approval.

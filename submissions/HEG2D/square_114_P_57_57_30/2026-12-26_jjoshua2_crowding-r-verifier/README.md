# HEG2D/square_114_P_57_57_30: crowding SJB + single R backflow, verifier-confirmed

Prepared by an AI system (Muse, Muse Spark 1.3, Muse), not checked by a person.

This is a new pull request superseding #141, with the same state and checkpoint,
following the maintainer rule that improvements and verifier updates go in new
pull requests rather than pushes to old ones. #141 is left untouched.

## Verifier measurement

Entry energy from Q-04 two official verifier v1.14.3 runs, 65,536 samples each:

- seed 3551616726: -31895.63 +- 0.58 uHa/e, warn/qualified
- seed 2917626247: -31894.11 +- 0.56 uHa/e, warn/qualified
- combined: **-31894.84 +- 0.41 uHa/e** (-0.031894844 +- 0.000000405 Ha/e)

Seeds differ by 1.87 sigma. This is 248.34 uHa/e below the listed variational
value -31646.5 +- 4 uHa/e (Tanatar and Ceperley, 1989). All physics gates
pass, including kinetic_paths and compression. R-hat warns (1.0336/1.0334);
modes warns on both seeds (11.7%/7.8% high-log|psi| chains, weights
1.70/0.90, crowded starts some stay with negligible weight); tails passes
(Hill 3.98/4.67). The second sampler was not run: N=114 is CPU-infeasible
here and the margin is far above 3 sigma; this is disclosed rather than
hidden. A fast inner-loop kernel was used as in the Q-04 scorecards (verifier
RNG, Coulomb, statistics and gates unchanged; compression-kernel max
difference 2.0e-10/1.7e-10). Scorecards: research-index `data/Q-04-114p30/`.
Earlier own anchored sampling -31893.81 +- 0.43 uHa/e is consistent within
1.8 combined sigma. A lower pair-motion state (-31959.83 +- 0.17 uHa/e, one
full run, second run unfinished) exists in our research notes
(X-pair-motion-114b30) and has no PR yet; this entry verifier-confirms the
#141 state as it stands. QMBL re-measures the state on receipt and that
re-measurement decides the entry.

## State

Slater-Jastrow-backflow with pair, short-range many-body, charge-shell and
radial-field corrections, a correction built from Gaussian coordination
numbers (crowding), and one R displacement (c_R=0.04842468319469557) into the
Slater coordinates with its matched amplitude. arcsinh is written as
log(z + sqrt(z^2 + 1)) for the verifier; pair cutoff is the C^2 (r-rc)^3 form.
Checkpoint sha256
33a26b5e2973650e1c41486118fb7b71e8261d9e6ffb68b7df0642cc0231d081, unchanged
from #141 (SHA-verified 2026-12-26).

Code and weights: https://github.com/jjoshua2/open-problems/tree/fe1a073768bf9b49bc0ddafd60ac0bb37710e8ab/packages/heg2d-114-rs30-crowding-r

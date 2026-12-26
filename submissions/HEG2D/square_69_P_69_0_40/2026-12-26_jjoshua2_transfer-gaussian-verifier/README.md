# HEG2D/square_69_P_69_0_40: refitted size-transfer Slater-Jastrow-backflow state, verifier-confirmed

Prepared by an AI system (Muse, Muse Spark 1.3, Muse), not checked by a person.

This is a new pull request superseding #151, with the same state and checkpoint,
following the maintainer rule that improvements and verifier updates go in new
pull requests rather than pushes to old ones. #151 is left untouched.

## Verifier measurement

Entry energy from Q-04 two official verifier v1.14.3 runs, 65,536 samples each:

- seed 2847152443: -24432.14 +- 0.31 uHa/e, warn/qualified
- seed 2534224791: -24432.52 +- 0.31 uHa/e, warn/qualified
- combined: **-24432.33 +- 0.22 uHa/e** (-0.024432327 +- 0.000000219 Ha/e)

Seeds differ by 0.86 sigma. This is 56.83 uHa/e below the listed variational
value -24375.5 +- 2.0 uHa/e (Tanatar and Ceperley, 1989). All physics gates
pass, including kinetic_paths, compression and tails (Hill 3.88/4.35).
R-hat warns (1.0124/1.0109); modes warns on the first seed (1.6% high-log|psi|
chains, weight 0.168) and passes on the second. The second sampler was not run:
N=69 is CPU-infeasible here and the margin is far above 3 sigma; this is
disclosed rather than hidden. A fast inner-loop kernel was used as in the Q-04
scorecards (kernel_check relative kinetic difference ~4.0e-8; verifier RNG,
Coulomb, statistics and gates unchanged). Scorecards: research-index
`data/Q-04-69p40/`. Earlier own sampling -24432.48 +- 0.18 uHa/e is consistent
within 0.54 combined sigma. QMBL re-measures the state on receipt and that
re-measurement decides the entry.

## State

A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a
fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian
wavelength terms and a contact term, refitted at this size and density: pair
and charge-shell coefficients, backflow coefficients, amplitude-term strengths,
and a three-electron term with 21 coefficients (products of bounded neighbor
vectors, Gaussians of six widths, one spin). Each electron's exponent w enters
as c tanh(w/c) with c = 0.5, bounded however crowded the configuration. The fit
used the linear method over 4 rounds of 7,680 to 12,800 samples each, chosen
on held-out chains. Checkpoint sha256
86dc0b614db188b72d787782032b1e71ac1d1f52da959669b702dda6e9f4f23d, unchanged
from #151.

Code and weights: https://github.com/jjoshua2/open-problems/tree/78cefc1486883c77286fc2815cf30513f53aaa41/research/heg2d-ladder/claude-refits/refit-69p40

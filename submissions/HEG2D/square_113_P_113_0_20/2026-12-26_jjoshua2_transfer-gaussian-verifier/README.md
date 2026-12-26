# HEG2D/square_113_P_113_0_20: refitted size-transfer Slater-Jastrow-backflow state, verifier-confirmed

Prepared by an AI system (Muse, Muse Spark 1.3, Muse), not checked by a person.

This is a new pull request superseding #114, with the same state and checkpoint,
following the maintainer rule that improvements and verifier updates go in new
pull requests rather than pushes to old ones. #114 is left untouched.

## Verifier measurement

Entry energy from Q-04 two official verifier v1.14.3 runs, 65,536 samples each:

- seed 3519516332: -46224.60 +- 0.46 uHa/e, warn/qualified
- seed 2933514696: -46224.49 +- 0.46 uHa/e, warn/qualified
- combined: **-46224.54 +- 0.32 uHa/e** (-0.046224544 +- 0.000000324 Ha/e)

Seeds differ by 0.16 sigma. This is 194.54 uHa/e below the listed variational
value -46030 +- 5 uHa/e (Tanatar and Ceperley, 1989; the single listed row).
All physics gates pass, including kinetic_paths and compression. R-hat passes
(1.0077/1.0091); modes warns on both seeds (1.6%/3.1% high-log|psi| chains,
weights 0.132/0.249); tails passes on the first seed (Hill 3.58) and warns on
the second (Hill 2.85). The second sampler was not run: N=113 is
CPU-infeasible here and the margin is far above 3 sigma; this is disclosed
rather than hidden. A fast inner-loop kernel was used as in the Q-04
scorecards (kernel_check relative kinetic difference 8.5e-9/1.1e-7; verifier
RNG, Coulomb, statistics and gates unchanged). Scorecards: research-index
`data/Q-04-113p20/`. Earlier own sampling -46225.36 +- 0.84 uHa/e is
consistent within 0.91 combined sigma. QMBL re-measures the state on receipt
and that re-measurement decides the entry.

## State

A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a
fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian
wavelength terms and a contact term, refitted at this size and density: pair
and charge-shell coefficients, backflow coefficients, amplitude-term strengths,
and a three-electron term with 21 coefficients (products of bounded neighbor
vectors, Gaussians of six widths, one spin). Each electron's exponent w enters
as c tanh(w/c) with c = 0.5, bounded however crowded the configuration. The fit
used the linear method over 3 rounds of 3,720 to 7,680 samples each, chosen
on held-out chains. Checkpoint sha256
e55b13f6175125043b7c8ce7a579da2d50107693c3f87bb7d50142dbe5e1044c, unchanged
from #114.

Code and weights: https://github.com/jjoshua2/open-problems/tree/ffe3b3b8c6162da606608d3947faa01f864df243/research/heg2d-ladder/claude-refits/refit-113p20

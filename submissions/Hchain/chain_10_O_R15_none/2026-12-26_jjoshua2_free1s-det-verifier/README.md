# free-atom 1s determinants on Hchain/chain_10_O_R15_none

Verifier-only resubmission of PR #171 with the same pinned
state/checkpoint; the old PR is untouched. Simple free-atom limit state
(not a discovery): alternating-spin Slater determinants of free hydrogen
1s orbitals exp(-|r-R_a|), up orbitals on even sites, down on odd,
antisymmetry included. At R=15 bohr the 10 atoms are nearly free, so
-0.5 Ha/atom already sits below the listed FermiNet value
-0.499989(1) Ha/atom (Pfau et al. 2020); no listed
projected/extrapolated row. JAX state `state.py:build` at the pinned
code URL; checkpoint npz holds zeta=1, a=0.
Licence Apache-2.0 for code and checkpoint.

Entrant -0.499998358 +/- 9.18e-07 Ha/atom: margin 9.36 uHa/atom below
the listed value (6.9 combined sigma including the listed sigma).

## Measurement

Entry energy is from the official verifier v1.14.3 `op_verify.py score`
seed 1, 131,072 samples (reduced budget; official 2^20/measurement),
status warn on R-hat only (1.0167), qualified True. Tails, modes and
all physics gates pass, including kinetic_paths and compression;
full gate output is in `log.txt`. Second sampler not run: margin is
well above 3 sigma and tails/modes pass (tiered rule), disclosed here.

PR #171 pooled own NumPy sampling (-0.50000088 +/- 6.65e-07 Ha/atom)
with this verifier run. Own sampling is not used in this entry energy.
QMBL re-measurement decides.

## AI involvement

Prepared end to end by Muse Spark (AI, harness Muse) at the account
owner's direction; not checked by a person.

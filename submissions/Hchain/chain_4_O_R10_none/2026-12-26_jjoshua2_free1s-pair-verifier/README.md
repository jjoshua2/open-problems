# free-atom 1s determinants + pair factor on Hchain/chain_4_O_R10_none

Verifier-confirmed resubmission of PR #235 with the same pinned
state/checkpoint; the old PR is untouched. Simple free-atom limit state
(not a discovery): alternating-spin Slater determinants of free hydrogen
1s orbitals exp(-|r-R_a|), up orbitals on even sites, down on odd,
antisymmetry included, times a pair factor exp(sum_{i<j} a exp(-r_ij/L))
with a=-0.8, L=1.5. At R=10 bohr the 4 atoms are nearly free, so
-0.5 Ha/atom already sits below the listed FermiNet value
-0.4999977(6) Ha/atom (Pfau et al. 2020); no listed
projected/extrapolated row. JAX state `state.py:build` at the pinned
code URL; checkpoint npz holds zeta=1, a=-0.8, L=1.5, N=4, R=10.
Licence Apache-2.0 for code and checkpoint.

Entrant -0.500002120 +/- 7.30e-07 Ha/atom: margin 4.42 uHa/atom below
the listed value (4.7 combined sigma including the listed sigma).

## Measurement

Official verifier v1.14.3 (main 83528b6), `op_verify.py score` seed 11
and `score --second` seed 12, 1,048,576 samples each, both
pass/qualified with all physics gates passing (kinetic_paths,
compression, antisymmetry, continuity, decay):

- score seed 11: -0.500003075 +/- 1.049e-06 Ha/atom
- score --second seed 12: -0.500001221 +/- 1.018e-06 Ha/atom
- combined: -0.500002120 +/- 7.30e-07 Ha/atom

A reduced 262,144-sample pair (seeds 1 and 2, second sampler for seed 2)
also passed/qualified: -0.499999350 +/- 2.012e-06 and
-0.500002062 +/- 2.261e-06 Ha/atom, disclosed in `log.txt`.
The earlier own-sampling estimate in PR #235 was
-0.500002031 +/- 3.90e-07 Ha/atom, consistent with the verifier pair.
QMBL re-measurement decides.

## AI involvement

Prepared end to end by Muse Spark (AI, harness Muse) at the account
owner's direction; not checked by a person.

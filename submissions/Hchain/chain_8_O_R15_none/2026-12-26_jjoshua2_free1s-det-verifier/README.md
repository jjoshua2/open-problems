# free-atom 1s determinants on Hchain/chain_8_O_R15_none

Prepared by an AI system (Muse Spark, harness Muse) at the account
owner's direction; not checked by a person.

Verifier-pair resubmission of PR #173: same pinned state and checkpoint,
old PR untouched. Simple free-atom limit state (not a discovery):
alternating-spin Slater determinants of free hydrogen 1s orbitals
exp(-|r-R_a|), up orbitals on even sites, down on odd, antisymmetry
included. At R=15 bohr the 8 atoms are nearly free, so -0.5 Ha/atom
already sits below the listed FermiNet value -0.499993(2) Ha/atom
(Pfau et al. 2020); no listed projected/extrapolated row.

## Measurement

Entry energy from a full-budget official verifier v1.14.3 pair,
1,048,576 samples each:

- `op_verify.py score` seed 20261226: -0.500000378 +/- 3.22e-07 Ha/atom,
  status pass, qualified True
- `op_verify.py score --second` seed 20261227: -0.500000255 +/- 3.27e-07
  Ha/atom, status pass, qualified True

Inverse-variance combined: **-0.500000317 +/- 2.29e-07 Ha/atom**,
margin 7.32 uHa/atom below listed (3.6 combined sigma); samplers agree
within 0.27 sigma. All sampling gates pass (chains/rhat/ess/
sigma_agreement/thermalisation/tails/acceptance/modes) and all physics
gates pass including kinetic_paths and compression. Gate details in
log.txt. Earlier PR #173 pooled own sampling with a reduced verifier
run; own sampling is not used in this entry energy. QMBL re-measurement
decides.

Licence Apache-2.0 for code and checkpoint.

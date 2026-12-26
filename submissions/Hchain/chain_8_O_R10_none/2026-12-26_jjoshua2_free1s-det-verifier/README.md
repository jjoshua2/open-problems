# free-atom 1s determinants on Hchain/chain_8_O_R10_none

Prepared by an AI system (Muse Spark, harness Muse) at the account
owner's direction; not checked by a person.

Verifier-pair resubmission of PR #172: same pinned state and checkpoint,
old PR untouched. Simple free-atom limit state (not a discovery):
alternating-spin Slater determinants of free hydrogen 1s orbitals
exp(-|r-R_a|), up orbitals on even sites, down on odd, antisymmetry
included. At R=10 bohr the 8 atoms are nearly free, so -0.5 Ha/atom
already sits below the listed FermiNet value -0.499985(3) Ha/atom
(Pfau et al. 2020); no listed projected/extrapolated row.

## Measurement

Entry energy from a full-budget verifier pair (research-stable 2.2
first+second protocol, unchanged upstream verifier v1.14.3 scorer),
1,048,576 samples each:

- `op_verify.py score` seed 20261228: -0.500001320 +/- 1.23e-06 Ha/atom,
  status pass, qualified True
- `op_verify.py score --second` seed 20261229: -0.499999836 +/- 1.20e-06
  Ha/atom, status pass, qualified True

Inverse-variance combined: **-0.500000562 +/- 8.57e-07 Ha/atom**,
margin 15.56 uHa/atom below listed (5.0 combined sigma); samplers agree
within 0.87 sigma. All sampling gates pass (chains/rhat/ess/
sigma_agreement/thermalisation/tails/acceptance/modes) and all physics
gates pass including kinetic_paths and compression. Gate details in
log.txt. Earlier PR #172 pooled own sampling with a reduced verifier
run; own sampling is not used in this entry energy. QMBL re-measurement
decides.

Licence Apache-2.0 for code and checkpoint.

# free-atom 1s determinants on Hchain/chain_6_O_R10_none

Prepared by an AI system (Muse Spark, harness Muse) at the account
owner's direction; not checked by a person.

Verifier-pair resubmission of PR #174: same pinned state and checkpoint,
old PR untouched. Simple free-atom limit state: alternating-spin determinants of free 1s orbitals exp(-|r-R_a|). Listed variational FermiNet value
-0.499991 Ha/atom (Pfau et al. 2020); no listed projected/extrapolated row.

## Measurement

Entry energy from a full-budget upstream verifier pair (research-stable 2.4
first+second protocol, unchanged upstream verifier v1.14.3 scorer),
1,048,576 samples each:

- `op_verify.py score` seed 20261230: -0.499999238 +/- 1.199e-06 Ha/atom,
  status pass, qualified True
- `op_verify.py score --second` seed 20261231: -0.500000400 +/- 1.318e-06
  Ha/atom, status pass, qualified True

Inverse-variance combined: **-0.499999764 +/- 8.869e-07 Ha/atom**,
margin 8.76 uHa/atom below listed (4.0 combined sigma); samplers agree
within 0.65 sigma. All sampling gates pass and all physics
gates pass including kinetic_paths and compression. Gate details in
log.txt. Earlier PR #174 pooled own sampling with reduced verifier
run(s); own sampling is not used in this entry energy. Sandbox off
disclosed (VM unshare /proc unavailable; pinned own code only).
QMBL re-measurement decides.

Licence Apache-2.0 for code and checkpoint.

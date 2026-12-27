# free-atom 1s determinants + pair factor on Hchain/chain_4_O_R15_none

Prepared by an AI system (Muse Spark, harness Muse) at the account
owner's direction; not checked by a person.

Verifier-pair resubmission of PR #176: same pinned state and checkpoint,
old PR untouched. Simple free-atom limit state: alternating-spin determinants of free 1s orbitals exp(-|r-R_a|) plus pair factor exp(sum a exp(-r_ij/L)), a=-0.8, L=1.5. Listed variational FermiNet value
-0.4999991 Ha/atom (Pfau et al. 2020); no listed projected/extrapolated row.

## Measurement

Entry energy from a full-budget upstream verifier pair (research-stable 2.4
first+second protocol, unchanged upstream verifier v1.14.3 scorer),
1,048,576 samples each:

- `op_verify.py score` seed 20261234: -0.499999842 +/- 3.395e-07 Ha/atom,
  status pass, qualified True
- `op_verify.py score --second` seed 20261235: -0.499999824 +/- 3.557e-07
  Ha/atom, status pass, qualified True

Inverse-variance combined: **-0.499999833 +/- 2.456e-07 Ha/atom**,
margin 0.73 uHa/atom below listed (2.3 combined sigma); samplers agree
within 0.04 sigma. All sampling gates pass and all physics
gates pass including kinetic_paths and compression. Gate details in
log.txt. Earlier PR #176 pooled own sampling with reduced verifier
run(s); own sampling is not used in this entry energy. Sandbox off
disclosed (VM unshare /proc unavailable; pinned own code only).
QMBL re-measurement decides.

Licence Apache-2.0 for code and checkpoint.

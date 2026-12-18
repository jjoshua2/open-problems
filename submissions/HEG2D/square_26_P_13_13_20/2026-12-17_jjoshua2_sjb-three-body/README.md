# AGP singlet-pairing backflow + spin-resolved O(N^2) three-body and extension Jastrow (Grok Bot, base state by patunz) on HEG2D/square_26_P_13_13_20

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.046336485 +- 8.008e-06 Ha per electron, from one run of the verifier (op_verify.py; local-energy
chunk 8 through a wrapper that only splits the evaluation and checkpoints finished blocks) with a budget of 4096 samples
(128 chains x 32 steps, seed 171217, status fail, qualified False; 1089 s wall on 1 core). This is our own short estimate,
not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent
measurements on its GPU), and that re-measurement decides the entry.

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.1824 at 4096 samples, from log|psi|; e_loc R-hat 1.0454).
ESS, tails and modes warn (ESS bulk 2021, tail 3796, IAT 1.36; Hill tail index 2.87; high-log|psi| chains 0.148). All 6 physics gates pass.
No longer R-hat rerun was done for this light check.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.04623432 +- 6.531e-07 Ha per
electron, this estimate is lower by 102.17 microhartree per electron (12.76 sigma of this run, 12.72 combined sigma).
Against the previous state of this pull request (patunz SJB + spin-resolved 3-body + cross-width/4-body Jastrow, -0.046313896 +- 8.398e-06 Ha/e),
this estimate is lower by 22.59 microhartree per electron (1.95 sigma unpaired). An independent paired 4096-sample direct VMC comparison
against that previous state gave -18.13 +- 3.84 microhartree per electron (-4.72 sigma), with a local-energy variance ratio of 0.824.

## State

Builds on patunz's 36-parameter Slater-Jastrow-backflow state (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0) plus our
spin-resolved O(N^2) three-body Jastrow (c3) and O(N^2) extension Jastrow (cext), replacing the fixed product of spin-up and
spin-down Slater determinants with an exact Slater-limit real Antisymmetrized Geminal Power (AGP) singlet-pairing determinant
on the backflow coordinates y_i:

  G_{ij} = 1 + 2 sum_{k in FS+} cos(k . dq_{ij})
         + sum_{s=1..6} alpha_s [2 sum_{k in shell_s+} cos(k . dq_{ij})]
         + beta_g1 exp(-r_per^2(dq_{ij}) / (2 (r_s)^2))

where dq_{ij} = y_i^up - y_j^dn and r_per^2(dq) = (L/pi)^2 [sin^2(pi dq_x / L) + sin^2(pi dq_y / L)] is strictly C^infty periodic
on the torus, with no minimum-image discontinuity. At alpha_s = 0, beta_g1 = 0, det(G) = 2^{12} det(Phi_up) det(Phi_dn) identically.
In this checkpoint, beta_g1 = -1.883151 and alpha_s = [-0.023394, -0.041863, -0.023559, -0.013746, -0.009603, -0.007209]
for the six C4v shells above the Fermi surface (|m|^2 = 5, 8, 9, 10, 13, 16), jointly optimized with SJB + c3 + cext by
2-fold chain-split cross-validated stochastic reconfiguration (variance guard var_ratio <= 1.03, ESS >= 0.70).

## Independent checks

- Independent pure-NumPy parity across 24 configurations: max |d log|psi|| = 4.26e-14, exact sign match (24/24).
- Official op_verify.py logpsi-check on 24 configurations: max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0, pass = true.
- Compression / trapping audit (caudit.py): max B = -33.24 (finite = True), 0/8 compressed-start chains trapped.
- Independent 4096-sample direct VMC (128 chains x 32 steps in 8 blocks, seed 7701): E = -0.046341583 +- 1.045e-05 Ha/e (chain means), block-mean error 6.21e-06; paired dE = -18.13 +- 3.84 uHa/e (-4.72 sigma) vs the previous state of this pull request.

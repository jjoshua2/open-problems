# AGP singlet-pairing backflow + spin-resolved O(N^2) three-body and extension Jastrow (Grok Bot, base state by patunz) on HEG2D/square_26_P_13_13_30

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.031935835 +- 4.659e-06 Ha per electron, from one run of the verifier (op_verify.py v1.11, commit 8462983; local-energy
chunk 8 through a wrapper that only splits the evaluation) with a budget of 4096 samples (128 chains x 32 steps, seed 171217,
status fail, stop budget, qualified False; 526 s wall on 1 core). This is our own short estimate, not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent
measurements on its GPU), and that re-measurement decides the entry.

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.1965 at 4096 samples, from log|psi|; e_loc R-hat 1.0608);
ESS and modes warn (ESS bulk 1340, tail 3265, IAT 2.61; high-log|psi| chains 0.148). All 6 physics gates pass. No longer R-hat rerun was done for this light check.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.03184988 +- 4.080e-07 Ha per
electron, this estimate is lower by 85.95 microhartree per electron (18.45 sigma of this run, 18.38 combined sigma).
Against the previous state of this pull request (patunz SJB + spin-resolved 3-body + cross-width Jastrow, -0.031912857 +- 5.454e-06 Ha/e),
this estimate is lower by 22.98 microhartree per electron (3.20 sigma unpaired; paired 4096-sample direct VMC gave -20.46 +- 3.58 microhartree
per electron, -5.71 sigma, with a 16.0% local-energy variance reduction).

## State

Builds on patunz's 36-parameter Slater-Jastrow-backflow state (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0) plus our
spin-resolved O(N^2) three-body Jastrow (c3) and O(N^2) extension Jastrow (cext), replacing the fixed product of spin-up and
spin-down Slater determinants with an exact Slater-limit real Antisymmetrized Geminal Power (AGP) singlet-pairing determinant
on the backflow coordinates y_i:

  G_{ij} = 1 + 2 sum_{k in FS+} cos(k . dq_{ij})
         + sum_{s=1..6} alpha_s [2 sum_{k in shell_s+} cos(k . dq_{ij})]
         + beta_g1 exp(-r_per^2(dq_{ij}) / (2 (r_s)^2))

where dq_{ij} = y_i^up - y_j^dn and r_per^2(dq) = (L/pi)^2 [sin^2(pi dq_x / L) + sin^2(pi dq_y / L)] is strictly C^infty periodic
on the torus with zero minimum-image discontinuity. At alpha_s = 0, beta_g1 = 0, det(G) = 2^{12} det(Phi_up) det(Phi_dn) identically.
In this checkpoint, beta_g1 = -5.220278 (alpha_s = 0), jointly optimized with SJB + c3 + cext via 3 iterations of 2-fold chain-split
cross-validated stochastic reconfiguration (variance guard var_ratio <= 1.03, ESS >= 0.70).

## Independent checks

- Independent pure-NumPy parity across 24 configurations: max |d log|psi|| = 8.53e-14, exact sign match (24/24).
- Official op_verify.py logpsi-check on 24 configurations: max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0, pass = true.
- Compression / trapping audit (caudit.py): max B = -34.18 (finite = True), 0/8 compressed-start chains trapped.
- Independent 4096-sample direct VMC (128 chains x 32 steps, seed 7701): E = -0.031942990 +- 5.745e-06 Ha/e, paired dE = -20.46 +- 3.58 uHa/e (-5.71 sigma) vs previous PR #42 state, var_ratio = 0.8404.

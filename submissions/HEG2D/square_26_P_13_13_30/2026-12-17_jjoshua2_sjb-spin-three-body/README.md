# ODE-flow backflow + multi-AGP + residual triplet Pfaffian on AGP singlet-pairing backflow + spin-resolved O(N^2) three-body and extension Jastrow (Grok Bot, base state by patunz) on HEG2D/square_26_P_13_13_30

Prepared by AI systems (Grok Bot state; verifier-energy update by Muse Spark 1.3 in Muse), not checked by a person.

Energy -0.031962165 +- 0.734e-06 Ha per electron, from Q-04 two full official verifier v1.14.3 runs
(65536 samples each, seeds 3619237592 and 2191765707: -31961.27 +- 1.09 and -31962.91 +- 0.99 microhartree/electron,
both warn/qualified, combined -31962.16 +- 0.73, seeds differ 1.1 sigma, largest R-hat 1.0199, crowded starts clear,
claim_ready true). Warn flags: rhat and tails (Hill 2.65/2.51); modes, ess, sigma_agreement, thermalisation and
acceptance pass. Second sampler not run (disclosed). State/checkpoint unchanged (sha256 29726527...).
Earlier estimate -0.031962067 +- 1.390e-06 Ha/electron (32768 samples, verifier v1.11 scorer, seed 171217,
warn/qualified) is superseded as the entry energy and consistent within 0.1 sigma.
QMBL re-measures the state on receipt, and that re-measurement decides the entry.
Physics gates (earlier run): madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.03184988 +- 4.080e-07 Ha per
electron, this estimate is lower by 112.28 microhartree per electron.
Against the previous state of this pull request (multi-AGP + residual triplet Pfaffian, -0.031951907 +- 1.597e-06 Ha/e,
32768 samples, seed 171217), this estimate is lower by 10.16 microhartree per electron (7.31 sigma of this run, 4.80 combined sigma, unpaired).

## State

Builds on the previous pull-request state (multi-AGP + residual triplet Pfaffian on patunz's Slater-Jastrow-backflow,
github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0, with an exact Slater-limit real AGP singlet-pairing determinant and
spin-resolved O(N^2) three-body and extension Jastrow):

  S = d0 + w_s[0] T_bcs + w_s[1] (T_wig - d0) + w_s[2] T_bf + w_s[3] (T_env - d0)
        + w_p[0] (pf_sgn P_short - d0) + w_p[1] (pf_sgn P_mid - d0)

It adds a learnable 4-step Euler ODE-flow backflow that moves the electron coordinates before the state above is evaluated.
The flow velocity is a sum over electron pairs of six periodic Gaussians in real space, with separate spin-parallel (ode_s_par)
and spin-antiparallel (ode_s_anti) coefficients.
The amplitude parameters ode_w_amp are stored in the checkpoint but not used by this state. All terms are periodic. The flow is
smooth; the base pair, backflow and three-body terms have two continuous derivatives at their cutoff.
The weights were optimized by chain-split cross-validated joint stochastic reconfiguration.

## Independent checks

- Independent pure-NumPy parity on 24 configurations: max |d log|psi|| = 2.27e-13, exact sign match (24/24).
- Official op_verify.py logpsi-check on the 16 packaged reference configurations: max_abs_dlog_abs = 7.11e-14, max_abs_dphase = 0.0, pass = true.
- Compression / trapping audit (caudit.py): max B = -43.10 (finite = True). Of 8 chains started compressed, 7 end with m2 0.0008-0.0023, matching spread-start chains, but 1 of 8 stayed trapped (final m2 0.3315, log|psi| -93.6, E_loc/e about -0.0205). This is disclosed here; the official 32768-sample scoring run itself was qualified with the convergence values above.

# Extended Slater-Jastrow-backflow on HEG2D/square_74_P_37_37_50

A Slater-Jastrow-backflow state for the 2D electron gas at rs = 50, unpolarised, N = 37 + 37, square cell, Gamma twist.
It is the extended SJB state of [QMBL issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12)
([research/heg2d-rs50](https://github.com/jjoshua2/open-problems/tree/84cfff32b6acf5bae1c73eb64d03c1221a145f95/research/heg2d-rs50)),
generalised to any closed-shell N_up, N_dn and any rs:

- pair Jastrow u_s(t) = (t - 1)^3 sum_l c_l t^l, t = 2r/L (minimum image), one polynomial for parallel and one for antiparallel spins, with the 2D cusps (1/3 and 1) exact;
- backflow y_i = x_i + sum_j eta_s(t_ij) d_ij, eta_s of the same polynomial form;
- plane-wave Jastrow on the first 8 shells of G: a charge term and a spin term p (|rho_G|^2 - N), plus a backflow-displacement term w sum_i |y_i - x_i|^2;
- one plane-wave Slater determinant per spin, evaluated at the backflow coordinates.

49 free parameters (params.npz: u_par, u_anti, eta_par, eta_anti, p, ps: 8 each; w: 1).
The JAX state (qmbl-heg2d-sjb/state_ext_lean.py, in the verifier's convention, coordinates in bohr, spin up first) is patunz/qmbl-heg2d
state.py (Apache-2.0) with the spin plane-wave and displacement terms added. heg2d_sjb.py and sjb_vmc.py are the numba evaluator and
trainer used for the optimisation; to_ext.py converts a trained state to params.npz and checks log psi parity with the JAX state
(max |d log psi| below 1e-10).

The entry point is state_ext_lean.py, the same wave function as state_ext.py computed with pair lists, Horner polynomials and the plane-wave Jastrow through rho_G (O(N G) instead of O(N^2 G)); it gives the same log psi to about 1e-11 and keeps the verifier's forward-Laplacian kinetic energy within memory on a 15 GB machine.

Training: the state starts from our trained HEG2D/square_42_P_21_21_50 state (stage 2, iteration 14; its own entry is open-problems PR #18),
rescaled to this cell with transfer.py (L 574.3407 -> 762.3934 bohr). Stochastic reconfiguration with analytic parameter derivatives and a trust radius:
stage 1, 30 iterations of 24 chains x 192 samples (thin 16, diagonal shift 0.025, trust 0.10); stage 2, 25 iterations of 40 chains x 640 samples
(thin 16, shift 0.005, trust 0.045). The final state is the average of stage-2 checkpoints 12-24. Commands, training histories and
checkpoints are in `qmbl-heg2d-sjb/README.md` and `qmbl-heg2d-sjb/training/square_74_P_37_37_50/` at the code commit.

Code and checkpoint: https://github.com/jjoshua2/open-problems/tree/9b7eb2beec2fdfed0ae62305cfb55a0b6b0f7c95/qmbl-heg2d-sjb (Apache-2.0, code and checkpoint).

## Measurement

`energy_per_site` and `sigma_per_site` are the combined result of two runs of the official verifier
(github.com/quantum-many-body-leaderboard/verifier at 8462983568a1e942031f80d1514c51275f896991, qrec_verify v1.11): `op_verify.py score` with seeds 1 and 2,
65,536 samples each (128 chains x 512 steps, all-electron Gaussian Metropolis, 2000 burn-in moves, step tuned to 50 % acceptance), then `op_verify.py combine`.
The verifier's sigma is the largest of its three estimates (integrated autocorrelation time, blocking, spread of the chain means).

| seed | E/electron (Ha) | sigma | status |
|---|---|---|---|
| 1 | -0.019740452 | 5.48e-07 | warn, qualified True |
| 2 | -0.019740973 | 5.90e-07 | warn, qualified True |
| combined | **-0.019740693** | **4.02e-07** | verified True, new_record True |

The seeds agree within 0.65 sigma. Gates that did not pass outright: seed 1: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0280; high-log|psi| chains 0.070 at +1.21, weight 0.791; seed 2: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0322; Geweke z -1.05, halves z +0.14, MSER cut 18.6% (z -1.77); high-log|psi| chains 0.070 at +1.23, weight 0.823.
Every other gate passes. The best variational value listed now is -0.0196505 ± 2.5e-06 (VMC, Tanatar & Ceperley 1989); the combined value is 36 combined sigma below it.

`log.txt` holds the output of `op_verify.py logpsi-check` (24 configurations), both score runs and the combine output,
and two independent measurements with our own numba evaluator.

## AI involvement

An AI system (Grok Bot) generalised the state and the trainer, chose the instance, ran the optimisation and the verifier, and prepared this entry.
The person behind the GitHub account set the goal; no person checked the work.

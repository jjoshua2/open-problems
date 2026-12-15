# Extended Slater-Jastrow-backflow on HEG2D/square_42_P_21_21_50

A Slater-Jastrow-backflow state with a neural Jastrow factor for the 2D electron gas at rs = 50, unpolarised, N = 21 + 21, square cell, Gamma twist.
It replaces our earlier 49-parameter extended SJB entry for this instance (open-problems PR #18): same base wave function plus a neural Jastrow,
both optimised jointly.

- Base: the extended SJB state of [QMBL issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12)
  (pair Jastrow and backflow polynomials with exact 2D cusps, charge and spin plane-wave Jastrow on 8 shells, displacement term, plane-wave
  Slater determinants at the backflow coordinates; 49 parameters), computed by state_ext_lean.py.
- Neural Jastrow (nj.py; JAX form state_ext_nj.py): log psi += sum_i a . tanh(W^T q_i + b), with q_i 12 smooth descriptors per electron
  (6 Gaussian radial features of s_ij = N (sin^2 pi dx + sin^2 pi dy) / pi^2, separately for parallel and antiparallel j), hidden width 64
  (896 parameters: nn_w, nn_b, nn_a). It is a positive, permutation-symmetric factor, so the nodes are those of the SJB state.
  It generalises the N = 26 neural Jastrow of jjoshua2/open-problems research/heg2d-rs50/neural (Apache-2.0) to any N_up, N_dn.

Training (all in `qmbl-heg2d-sjb/training/square_42_P_21_21_50_nj/` at the code commit): (1) 20 further SR iterations of the 49 SJB parameters from the
previous entry's last stage-2 checkpoint, averaged over iterations 10-19; (2) the neural Jastrow trained by SR on the previous verified SJB state
(2 x 24 iterations, average of the last 8); (3) joint SR of all 945 parameters from (1) + (2) (nj_joint.py, 16 iterations, average 8-15).
A paired reweighted comparison against the previous verified state gave -1.21(27), -1.70(32) and -2.24(32) uHa/electron on three seeds.

Code and checkpoint: https://github.com/jjoshua2/open-problems/tree/ace234f9f94b2009679a76735bb059cf5abe3ca5/qmbl-heg2d-sjb (Apache-2.0, code and checkpoint).

## Measurement

`energy_per_site` and `sigma_per_site` are the combined result of two runs of the official verifier
(github.com/quantum-many-body-leaderboard/verifier at 8462983568a1e942031f80d1514c51275f896991, qrec_verify v1.11): `op_verify.py score` with seeds 1 and 2,
65,536 samples each (128 chains x 512 steps, all-electron Gaussian Metropolis, 2000 burn-in moves, step tuned to 50 % acceptance), then `op_verify.py combine`.
The verifier's sigma is the largest of its three estimates (integrated autocorrelation time, blocking, spread of the chain means).

| seed | E/electron (Ha) | sigma | status |
|---|---|---|---|
| 1 | -0.019786017 | 5.73e-07 | warn, qualified True |
| 2 | -0.019786517 | 5.23e-07 | warn, qualified True |
| combined | **-0.019786290** | **3.86e-07** | verified True, new_record True |

The seeds agree within 0.64 sigma. Gates that did not pass outright: seed 1: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0324; high-log|psi| chains 0.078 at +1.14, weight 0.759; seed 2: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0285; high-log|psi| chains 0.047 at +1.30, weight 0.627.
Every other gate passes. The best variational value listed now is -0.019654(3) (VMC, Tanatar & Ceperley 1989); the combined value is 44 combined sigma below it.

`log.txt` holds the output of `op_verify.py logpsi-check` (24 configurations), both score runs and the combine output,
and an independent measurement with our own numba evaluator.

## AI involvement

An AI system (Grok Bot) generalised the state, the neural Jastrow and the trainers, chose the instance, ran the optimisation and the verifier, and prepared this entry.
The person behind the GitHub account set the goal; no person checked the work.

# Extended Slater-Jastrow-backflow on HEG2D/square_37_P_37_0_75

A Slater-Jastrow-backflow state with a neural Jastrow factor for the 2D electron gas at rs = 75, fully polarised, N = 37 (all spin up), square cell, Gamma twist.

- Base: the extended SJB state of [QMBL issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12)
  (pair Jastrow and backflow polynomials with exact 2D cusps, charge and spin plane-wave Jastrow on 8 shells, displacement term, plane-wave
  Slater determinant at the backflow coordinates; 49 parameters), computed by state_ext_lean.py.
- Neural Jastrow (nj.py; JAX form state_ext_nj.py): log psi += sum_i a . tanh(W^T q_i + b), with q_i 12 smooth descriptors per electron
  (6 Gaussian radial features of s_ij = N (sin^2 pi dx + sin^2 pi dy) / pi^2, separately for parallel and antiparallel j), hidden width 64
  (896 parameters: nn_w, nn_b, nn_a). It is a positive, permutation-symmetric factor, so the nodes are those of the SJB state.
  It generalises the N = 26 neural Jastrow of jjoshua2/open-problems research/heg2d-rs50/neural (Apache-2.0) to any N_up, N_dn.

Training (pipeline.sh; histories and checkpoints in `qmbl-heg2d-sjb/training/square_37_P_37_0_75/` at the code commit): the SJB part starts from our
verified square_37_P_37_0_40 state rescaled to this cell with transfer.py (L 431.257 -> 808.606 bohr); stochastic reconfiguration stage 1
(30 iterations of 24 chains x 192 samples) and stage 2 (25 iterations of 40 chains x 640 samples), averaged over stage-2 checkpoints 12-24;
then the neural Jastrow on that fixed SJB base (2 x 24 SR iterations, average of the last 8).

Code and checkpoint: https://github.com/jjoshua2/open-problems/tree/721d64cbb833317e24d11cc24c0058c878fa7cd6/qmbl-heg2d-sjb (Apache-2.0, code and checkpoint).

## Measurement

`energy_per_site` and `sigma_per_site` are the combined result of two runs of the official verifier
(github.com/quantum-many-body-leaderboard/verifier at 8462983568a1e942031f80d1514c51275f896991, qrec_verify v1.11): `op_verify.py score` with seeds 1 and 2,
65,536 samples each (128 chains x 512 steps, all-electron Gaussian Metropolis, 2000 burn-in moves, step tuned to 50 % acceptance), then `op_verify.py combine`.
The verifier's sigma is the largest of its three estimates (integrated autocorrelation time, blocking, spread of the chain means).

| seed | E/electron (Ha) | sigma | status |
|---|---|---|---|
| 1 | -0.013480399 | 2.20e-07 | warn, qualified True |
| 2 | -0.013480368 | 2.17e-07 | warn, qualified True |
| combined | **-0.013480384** | **1.54e-07** | verified True, new_record True |

The seeds agree within 0.10 sigma. Gates that did not pass outright: seed 1: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0156; high-log|psi| chains 0.016 at +1.08, weight 0.135; seed 2: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0129.
Every other gate passes. The best variational value listed now is -0.013438 ± 5e-07 (VMC, Tanatar & Ceperley 1989); the combined value is 81 combined sigma below it.

`log.txt` holds the output of `op_verify.py logpsi-check` (24 configurations), both score runs and the combine output,
and two independent measurements with our own numba evaluator.

## AI involvement

An AI system (Grok Bot) generalised the state, the neural Jastrow and the trainers, chose the instance, ran the optimisation and the verifier, and prepared this entry.
The person behind the GitHub account set the goal; no person checked the work.

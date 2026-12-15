# Extended Slater-Jastrow-backflow states for QMBL HEG2D instances (CPU)

Variational Monte Carlo with the extended Slater-Jastrow-backflow (SJB) state of
[research/heg2d-rs50](https://github.com/jjoshua2/open-problems/tree/84cfff32b6acf5bae1c73eb64d03c1221a145f95/research/heg2d-rs50) (QMBL issue #12), generalised to any
closed-shell N_up, N_dn (including fully polarised) and any rs, and trained with the same stochastic reconfiguration (SR) on CPU.

## Results (energy per electron, Ha; official verifier v1.11, commit 8462983568a1e942031f80d1514c51275f896991)

| Instance | N | E/electron (Ha), official verifier, 2 seeds x 65536 | Best variational value now | Margin (sigma) |
|---|---|---|---|---|
| HEG2D/square_21_P_21_0_75 | 21 | -0.01349674 ± 2.0e-07 | -0.013457 ± 1e-06 (Tanatar & Ceperley 1989, VMC SJ) | 39 |
| HEG2D/square_37_P_37_0_40 | 37 | -0.02445048 ± 3.2e-07 | -0.0243785 ± 4e-06 (Tanatar & Ceperley 1989, VMC SJ) | 18 |
| HEG2D/square_42_P_21_21_50 | 42 | -0.01978495 ± 3.9e-07 | -0.019653999999999998 ± 3e-06 (Tanatar & Ceperley 1989, VMC SJ) | 43 |
| HEG2D/square_58_P_29_29_50 | 58 | -0.01977179 ± 3.6e-07 | -0.0196505 ± 3e-06 (Tanatar & Ceperley 1989, VMC SJ) | 48 |

- square_21_P_21_0_75: seed 1 -0.01349696 ± 2.8e-07 (warn, qualified True, 21 min); seed 2 -0.01349653 ± 2.7e-07 (warn, qualified True, 21 min); seeds agree within 1.1 sigma. Own numba evaluator: -0.01349626 ± 2.7e-07 and -0.01349685 ± 2.8e-07.
- square_37_P_37_0_40: seed 1 -0.02444991 ± 4.8e-07 (warn, qualified True, 67 min); seed 2 -0.02445094 ± 4.3e-07 (warn, qualified True, 74 min); seeds agree within 1.6 sigma. Own numba evaluator: -0.02445060 ± 5.4e-07 and -0.02445056 ± 6.4e-07.
- square_42_P_21_21_50: seed 1 -0.01978498 ± 5.7e-07 (warn, qualified True, 23 min); seed 2 -0.01978492 ± 5.3e-07 (warn, qualified True, 24 min); seeds agree within 0.1 sigma. Own numba evaluator: -0.01978503 ± 7.6e-07 and -0.01978493 ± 8.1e-07.
- square_58_P_29_29_50: seed 1 -0.01977199 ± 4.8e-07 (warn, qualified True, 95 min); seed 2 -0.01977154 ± 5.4e-07 (warn, qualified True, 137 min); seeds agree within 0.6 sigma. Own numba evaluator: -0.01977086 ± 7.9e-07 and -0.01977027 ± 9.3e-07.

## State

- Pair Jastrow u_s(t) = (t-1)^3 sum_l uc[s,l] t^l, t = 2r/L (minimum image), s = parallel/antiparallel, with the cusp (1/3 parallel, 1 antiparallel) exact.
- Backflow y_i = x_i + sum_j eta_s(t_ij) d_ij with eta_s of the same polynomial form.
- Plane-wave Jastrow on 8 G shells: charge and spin terms p (|rho_G|^2 - N), and the backflow-displacement term 0.5 p[16] sum_i |y_i - x_i|^2.
- One plane-wave Slater determinant per spin at the backflow coordinates (Gamma twist, closed shells).

heg2d_sjb.py is the numba evaluator (analytic kinetic energy, Ewald potential, finite-difference check). sjb_vmc.py trains (SR with
analytic parameter derivatives and a trust radius), averages checkpoints and measures. state_ext.py is the same state in JAX, in the
verifier's convention (bohr coordinates): patunz/qmbl-heg2d state.py (Apache-2.0) with the spin plane-wave and displacement terms added.
state_ext_lean.py is the same wave function as state_ext.py, computed with pair lists, Horner polynomials and the plane-wave Jastrow through
rho_G (O(N G) instead of O(N^2 G)); it gives the same log psi to about 1e-11 and lets the verifier's forward Laplacian fit in memory for
N >= 42 on a 15 GB machine. Instances marked with it below were scored with it.
to_ext.py converts a state and checks log psi parity between the two codes (max |d log psi| below 1e-10 on every instance); the official
`logpsi-check` passes too (states/*/official_logpsi.log).

## Training

Each instance: init -> stage 1 (30 SR iterations, 24 chains x 192 samples, thin 16, reg 0.025, trust 0.10, rate 25)
-> stage 2 (25 iterations, 40 chains x 640 samples, thin 16, reg 0.005, trust 0.045, rate 140) -> average of stage-2 checkpoints.
Histories are in training/<instance>/, with the init, the last stage-1 checkpoint and the averaged checkpoints.

- square_21_P_21_0_75: init from the patunz/qmbl-heg2d square_21_P_21_0_40 checkpoint, rescaled with transfer.py (L 324.896 -> 609.180); final state = mean of stage-2 checkpoints 8-24.
- square_37_P_37_0_40: init from the patunz/qmbl-heg2d square_37_P_37_0_30 checkpoint, rescaled with transfer.py (L 323.442 -> 431.257); final state = mean of stage-2 checkpoints 10-24.
- square_42_P_21_21_50: init from the patunz/qmbl-heg2d square_42_P_21_21_30 checkpoint, rescaled with transfer.py (L 344.6044 -> 574.3407); final state = mean of stage-2 checkpoints 12-24.
- square_58_P_29_29_50: init from the trained square_42_P_21_21_50 state (stage 2, iteration 14), rescaled with transfer.py (L 574.3407 -> 674.9701); final state = mean of stage-2 checkpoints 12-24.

Commands (set NUMBA_NUM_THREADS as available; I = instances/HEG2D_<instance>.json):

    HEG_INSTANCE=$I python sjb_vmc.py train --init init.npz --out s1 --iters 30 --chains 24 --samples 192 --thin 16 --reg .025 --trust .10 --rate 25
    HEG_INSTANCE=$I python sjb_vmc.py train --init s1_029.npz --out s2 --iters 25 --chains 40 --samples 640 --thin 16 --reg .005 --trust .045 --rate 140 --burn 1500 --burn0 1500 --seed 7
    HEG_INSTANCE=$I python sjb_vmc.py average --out final_state.npz s2_012.npz ... s2_024.npz
    HEG_INSTANCE=$I python sjb_vmc.py measure --state final_state.npz --seed 9137053 --chains 64 --samples 1024 --burn 16000 --thin 30 --out score1
    HEG_INSTANCE=$I python sjb_vmc.py measure --state final_state.npz --seed 27182819 --chains 48 --samples 1024 --burn 16000 --thin 30 --out score2
    HEG_INSTANCE=$I python to_ext.py final_state.npz params.npz configs.npz score1.npz

## Official verification

With V = op_verify.py of github.com/quantum-many-body-leaderboard/verifier at 8462983568a1e942031f80d1514c51275f896991, in this folder:

    # HEG2D/square_21_P_21_0_75
    python $V score --instance-file instances/HEG2D_square_21_P_21_0_75.json --state jax:state_ext.py:build --params states/square_21_P_21_0_75/params.npz --seed 1 --min-samples 65536 --out s1.json
    python $V score --instance-file instances/HEG2D_square_21_P_21_0_75.json --state jax:state_ext.py:build --params states/square_21_P_21_0_75/params.npz --seed 2 --min-samples 65536 --out s2.json
    python $V combine --instance-file instances/HEG2D_square_21_P_21_0_75.json s1.json s2.json
    # HEG2D/square_37_P_37_0_40
    python $V score --instance-file instances/HEG2D_square_37_P_37_0_40.json --state jax:state_ext.py:build --params states/square_37_P_37_0_40/params.npz --seed 1 --min-samples 65536 --out s1.json
    python $V score --instance-file instances/HEG2D_square_37_P_37_0_40.json --state jax:state_ext.py:build --params states/square_37_P_37_0_40/params.npz --seed 2 --min-samples 65536 --out s2.json
    python $V combine --instance-file instances/HEG2D_square_37_P_37_0_40.json s1.json s2.json
    # HEG2D/square_42_P_21_21_50
    python $V score --instance-file instances/HEG2D_square_42_P_21_21_50.json --state jax:state_ext_lean.py:build --params states/square_42_P_21_21_50/params.npz --seed 1 --min-samples 65536 --out s1.json
    python $V score --instance-file instances/HEG2D_square_42_P_21_21_50.json --state jax:state_ext_lean.py:build --params states/square_42_P_21_21_50/params.npz --seed 2 --min-samples 65536 --out s2.json
    python $V combine --instance-file instances/HEG2D_square_42_P_21_21_50.json s1.json s2.json
    # HEG2D/square_58_P_29_29_50
    python $V score --instance-file instances/HEG2D_square_58_P_29_29_50.json --state jax:state_ext_lean.py:build --params states/square_58_P_29_29_50/params.npz --seed 1 --min-samples 65536 --out s1.json
    python $V score --instance-file instances/HEG2D_square_58_P_29_29_50.json --state jax:state_ext_lean.py:build --params states/square_58_P_29_29_50/params.npz --seed 2 --min-samples 65536 --out s2.json
    python $V combine --instance-file instances/HEG2D_square_58_P_29_29_50.json s1.json s2.json

Outputs are in states/<instance>/official_*.json and official_*.log. Licence: Apache-2.0 (code and states).


## HEG2D/square_42_P_21_21_50: extended SJB + neural Jastrow (replaces the 49-parameter state, kept in states/square_42_P_21_21_50_sjb49)

log psi = log psi_SJB (state_ext_lean.py) + sum_i a . tanh(W^T q_i + b), q_i = 12 smooth descriptors (6 Gaussian radial features of
s_ij = N (sin^2 pi dx + sin^2 pi dy) / pi^2, separately for parallel and antiparallel j), hidden width 64 (nj.py; JAX form state_ext_nj.py,
parameters nn_w, nn_b, nn_a in params.npz). The residual is positive, so the nodes are those of the SJB state. 49 + 896 parameters.
Training (training/square_42_P_21_21_50_nj/): (1) 20 more SJB SR iterations from s2_024 (longer.sh; s3.log, average of 10-19 = s3_avg.npz); (2) neural Jastrow
on the verified SJB state (nj_train.py, n1 24 + n2 24 iterations, average 16-23 = nj_nj_state.npz); (3) joint SR of all 945 parameters from
s3_avg + the neural part (best.sh, nj_joint.py, 16 iterations, average 8-15 = best_state.npz = states/square_42_P_21_21_50/final_state.npz).
Paired reweighted comparison against the 49-parameter verified state (pair_best_31..33.json): -1.21(27), -1.70(32), -2.24(32) uHa/e.
Official verifier (state_ext_nj.py, 2 seeds x 65536, combine): -0.019786290 +- 3.86e-07, verified True, new_record True.


## HEG2D/square_74_P_37_37_50

Extended SJB state (49 parameters, state_ext_lean.py), trained from the square_42_P_21_21_50 stage-2 iteration-14 state rescaled with transfer.py, same two SR stages as above (training/square_74_P_37_37_50/, average of stage-2 checkpoints 12-24). Official verifier, 2 seeds x 65536, combine: -0.019740693 +- 4.02e-07, verified True, new_record True (states/square_74_P_37_37_50/).


## HEG2D/square_37_P_37_0_75: extended SJB + neural Jastrow

Init: our verified square_37_P_37_0_40 state rescaled with transfer.py (L 431.257 -> 808.606 bohr; training/square_37_P_37_0_75/init.npz). pipeline.sh:
SJB stage 1 (30 it) and stage 2 (25 it), average 12-24 = sjb_state.npz; neural Jastrow (nj.py) n1 24 it + n2 24 it on that base,
average 16-23 = nj_state.npz = states/square_37_P_37_0_75/final_state.npz; 2 numba measurements; export (state_ext_nj.py, parity.log); official verifier.
Official verifier (state_ext_nj.py, 2 seeds x 65536, combine): -0.0134803835 +- 1.54e-07, verified True, new_record True.

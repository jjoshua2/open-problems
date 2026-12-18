# Slater-Jastrow-backflow + spin-resolved O(N^2) three-body Jastrow + O(N^2) cross-width/four-body extension Jastrow (Grok Bot, base state by patunz) on HEG2D/square_42_P_21_21_30

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.031900761 +- 4.387e-06 Ha per electron, from one run of the verifier (op_verify.py v1.11, commit 8462983; local-energy
chunk 4 through a wrapper that only splits the evaluation) with a budget of 4096 samples (128 chains x 32 steps, seed 171217,
status fail, stop budget, qualified False; 1185 s wall on 1 core). This is our own short estimate, not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent
measurements on its GPU), and that re-measurement decides the entry.

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.2617 at 4096 samples, from log|psi|; e_loc R-hat 1.051);
ESS and modes warn (ESS bulk 1817, tail 3745, IAT 2.13; high-log|psi| chains 0.258). All 6 physics gates pass. No longer R-hat rerun was done for this light check.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.03184094 +- 3.693e-07 Ha per
electron, this estimate is lower by 59.82 microhartree per electron (13.63 sigma of this run, 13.59 combined sigma; total local-energy
variance 5.260e-05). It is also lower than the previous state of this pull request (spin-blind three-body Jastrow), -0.031860598 +- 5.666e-06, by 40.16 microhartree per electron.

State: patunz's 36-parameter Slater-Jastrow-backflow state for this instance, unchanged, multiplied by exp(c3 . F_spin3(R)) and by exp(cext . F_ext(R)). F_spin3 are 60 O(N^2) three-body features (15 spin-blind S_(m,w) and 45 spin-resolved Spp, Saa, Spa) for angular indices m in {1, 2, 3, 4, 6} and widths w in {1.2, 2.0, 3.0} r_s, with Spp + Saa + Spa = S_(m,w) identically. F_ext are O(N^2) extension features: 45 extension coefficients: 15 cross-width three-body couplings, 15 bounded bispectrum four-body invariants and 15 bounded quartic four-body terms. All features are periodic, smooth and node-safe (they multiply psi by a positive factor). The coefficients were fitted by two steps of 2-fold chain-split cross-validated kinetic-metric ridge (stochastic reconfiguration) on samples of the state, starting from patunz's state: step 1 fitted spin-blind three-body + cross-width + 4-body coefficients, step 2 fitted spin-resolved three-body + cross-width + 4-body coefficients on top; patunz's 36 base parameters were not changed. The scalar m = 0 terms are omitted because with them the states fail the compression test.

Credit: the base state and checkpoint are **patunz's** Slater-Jastrow-backflow state, https://github.com/patunz/qmbl-heg2d at commit
7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0); state.py in that repository is copied unchanged as patunz_state.py, and the 36
base parameters are byte-for-byte patunz's checkpoints/square_42_P_21_21_30.npz (sha256 a8dbe799bfe20b41acae02863e4281d2b7f46e8ac77c2f4a0a5b2e009c3cefc0).

Checks before scoring: compression audit passes (squeezing all electrons by c = 0.08 to 0.85 gives max B -110.17, min B -133.14 at c = 0.85;
chains started squeezed by 0.14 spread out cleanly, 0/8 trapped, final m2 0.0004-0.0014 vs spread-start 0.0006-0.0014, mean 0.00079 vs 0.00085).
log|psi| parity against an independent NumPy evaluation of patunz's state plus the spin-resolved three-body and extension features:
max 3.45e-14 on 64 configurations, phase difference 0.0. The official logpsi-check against the
16 reference configurations, with this state's own log|psi| stored, passes (max 0.0). Checkpoint SHA-256
964f337dc4cdd5c894d1fb847425838f3143fbdf73aed11767d75378da9ac80d.

Direct fresh-sample check of the same state (our own Metropolis, not the verifier): 4096 samples (128 chains, seed 41) gave -0.031911576 +- 7.57e-06 Ha per electron.

## Reproduce (verifier checkout with JAX installed)

    git clone -q https://github.com/jjoshua2/open-problems op && git -C op checkout -q 07db5500b24c793f56a1e0683d34e5b9ab784742 && cd op/qmbl-heg2d-spin-ext-three-body && echo "964f337dc4cdd5c894d1fb847425838f3143fbdf73aed11767d75378da9ac80d  states/square_42_P_21_21_30/params.npz" | sha256sum -c && JAX_ENABLE_X64=1 python $VERIFIER/op_verify.py logpsi-check --instance-file states/square_42_P_21_21_30/instance.json --state jax:state.py:build --params states/square_42_P_21_21_30/params.npz --configs states/square_42_P_21_21_30/configs.npz && JAX_ENABLE_X64=1 python $VERIFIER/op_verify.py score --instance-file states/square_42_P_21_21_30/instance.json --state jax:state.py:build --params states/square_42_P_21_21_30/params.npz --seed 171217 --min-samples 4096 --max-hours 2 --out score.json

($VERIFIER is the verifier checkout.)

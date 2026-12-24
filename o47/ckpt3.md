# O-47 checkpoint 3 (2026-12-24 ~01:35 ET), claim stays open

## Root cause of the direct-vs-jet local-energy discrepancy (two separate effects)

**1. Coordinate convention of the jet scorer (affects the stored O-47 scores).**
`score_arms.Scorer.arms` takes the flow INPUT x and returns arm log-weights and energies of the physical wavefunction at y = flow_16(x). The recorded samples p of `sampler.py` are physical positions (logshape = model(p)). `score_runs.py` passed p directly, so every stored score (`scores_s2.npz`) is the jet evaluated at flow(p), i.e. the arm at the flowed image of the sample, not at the sample.
Evidence (all_uniform block 60):
- jet gradient at input p vs autodiff gradient of the model at flow(p): max diff 3.6e-13 to 7.6e-13 (all six arms, two configs); jet gradient at input preimage(p) vs autodiff at p: 3.6e-13 to 6.9e-13. Jet at input p vs autodiff at p: 7.4 to 10.0.
- relative log-weights: with input = preimage(p), lw_k - lw_shape equals 2(log|psi_k(p)| - log|psi_shape(p)|) from adjust_state.model to <= 2e-12 (24 configs, jet_diag13). Stored weights (input = p) differ from the model weights by up to 1.67 in 2 log|psi|.
- lw at preimage minus 2(log model(p) - log native(p)) = +1.308557, the same for all six arms (constant offset only).
Fix: `o47/o47_rescore_preimage.py` inverts the flow step by step (fixed-point inversion of each Euler step; a whole-map fixed point failed on compressed-start configs, residual ~0.1) and scores at the preimage. Inverse residuals <= 9e-16 on all runs. Output `runs/<run>/scores_pre_s2.npz`, checkpointed per block, ~10 s/block. Running at checkpoint: 11-13 blocks done per run.

**2. The jet energy is an integration-by-parts (gradient-form) kinetic estimator, not the pointwise Laplacian local energy.**
Even at the matched point, the jet energy differs from the direct autodiff Laplacian-form energy H psi/psi:
shape, direct(p) vs jet(preimage(p)): +18.549, -0.417, +77.792 uHa/e on configs (60,0,0), (60,2,3), (60,4,5); base +26.528, +8.868, +61.459.
- The jet `div` term in cell_bank.group equals -u . grad_x log|det J_n(x)| to all printed digits at every step n = 1..16 (jet_diag14), which is the log-Jacobian term -u^T grad l of the integration-by-parts estimator in research/heg2d-rs50/neural/HEG2D-mixed/THEORY.md: e_d = e_0 + dV + s[u^T(B-I)u - u^T grad l] + ... . The linear/quadratic feature terms likewise match that estimator (2 s u^T (B-I) q, s q^T B q).
- Pure transported native state, direct minus jet, grows with flow steps: n=1 +6.438, n=2 +13.190, n=4 +27.643, n=8 +60.383, n=16 +141.643 uHa/e (cfg 60,0,0). Old-16 state at flow(p): direct -19844.9165 vs jet -19854.6464 (+9.730); cfg (60,4,5): -19760.0988 vs -19816.0455 (+55.947).
- The direct Laplacian-form energy is the exact pointwise local energy (finite differences reproduced it earlier; native state exact). The jet energy is exact only as an average under the appropriate weighted distribution, so pointwise disagreement is expected and does not by itself invalidate the archived means. It does mean a pointwise kinetic-balance comparison against stored jet energies is not meaningful; kinetic balance should compare direct T_lap and T_grad reweighted to each arm.

## Kinetic balance
o47_kinetic.py on all_uniform (stride 10) stopped after 3 blocks (blocks 0-2, unequilibrated; a box-wide OOM kill occurred ~01:20 ET). Those blocks are not usable for balance. Not finished.

## Runs
The single and mala18 samplers were resumed at ~01:16 ET and were killed by a box-wide OOM event ~01:20 ET. Completed blocks: single uniform/compressed 29 each, mala18 uniform/compressed 57 each. Not rescored in this session.

## Consequence
The O-47 increments reported so far were computed from scores at flow(p) instead of p. They must be recomputed from scores_pre_s2.npz before the claim is decided.

## Still to do
Finish preimage rescoring of all six runs; rerun endpoints on scores_pre_s2; rescore new single/mala18 blocks; kinetic balance from direct T_lap/T_grad; decide claim.

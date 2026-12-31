# Heisenberg/pyrochlore-2x2x6_96_P

We estimate **−0.49747003 ± 0.00001818** in S·S units per site. This state uses the pair orbitals of [#245](https://github.com/quantum-many-body-leaderboard/open-problems/pull/245). The original checkpoint and entry are unchanged.

## State and fit

Start with the signed pairing determinant in the balanced spin sector. Form its first two centered Hamiltonian images, 12 groups of bond contributions tied by the magnitudes of the pair orbitals, and products of the first three powers of the centered diagonal energy with all three global terms. Each local Hamiltonian action sums all allowed exchanges. Configuration averages are sampled.

Fit a global quadratic first. In the orthonormalized space add 0.1 times the squared residual around the training anchor energy and a 0.2 penalty for moving off the anchor. Take three Rayleigh–Ritz updates using the projected residual and the previous direction. The checkpoint gives a fixed linear combination. The energy reported here excludes the training penalties.

Training used 48 chains of 640 observations. Two independent screens used 64 chains of 768 observations each on a positive sampling density. The [energy-only fit](https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit/evidence/96) had a lower nominal energy but an unreliable error estimate. The [separate fit with a residual penalty](https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit/variance-plan.json) had already been frozen. We tested it once with two new seeds. Training, screening and the other state’s samples are excluded from the reported value.

## Running the state

Build the [C host](https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit) with `bash host.sh` using g++ and OpenMP on Linux x86-64. Use `--state c:host.so --params variance96.dat`. The checkpoint contains the orbital matrix, bonds, group assignments and coefficients. The code and checkpoint are available under Apache-2.0. There is no external local-energy kernel. Use `variance-evidence/variance-ref96.npz` for the fixed-input check. Both exports agree with their reference phases and are invariant under the tested permutations and batch sizes.

## Measurement

The [two measurements](https://github.com/jjoshua2/open-problems/actions/runs/52855411468/job/163623277710) used the [research verifier](https://github.com/jjoshua2/verifier/commit/986670bb285847f33a3fe917b9f64bea7a374723). QMBL remeasures independently. After 4,096 determinant-guided sweeps with full-target correction and 16 ordinary sweeps, the first sampler used 256 chains with 16 parallel tempering replicas. The second used 1,024 chains without tempering. Each contributed 65,536 observations. The inverse-variance combination uses the two chain-based errors. The energies differ by 0.031 combined standard errors.

- Seed 8909601 gave −0.49746950 ± 0.00002499. Hill tail index 2.21. Some split tail estimates were below two.
- Seed 8909602 gave −0.49747063 ± 0.00002649. Hill tail index 2.56, log-amplitude R-hat 1.0310, energy R-hat 1.0091, thermalization warning with MSER cut 16.7%, and high-log-amplitude mode warning with weight 0.507.

Both samplers qualified. Neither reported an unreliable sigma, skipped kernel check or nonfinite field. The warnings limit confidence in the quoted precision. The [full reports and diagnostics](https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit/variance-evidence) preserve the sampler statistics and warnings.

# Angular Jastrow correction

This experiment uses six spin-resolved vector sums already computed for the frozen bf2 backflow. Each electron has three length scales for like spins and three for unlike spins. Their 21 distinct pairwise dot products encode local angles. Multiplication by a positive factor preserves the nodal surface of the starting state.

For each pair of channels c,d the feature is 26 times the sum over electrons of the corresponding dot product. Let R be the scalar product of this feature vector with 21 coefficients. The updated wave function is the reference times exp(R). For fractional coordinates, D = 2 L² N. The local energy correction is −(ΔR + 2 ∇log|ψ₀|·∇R + |∇R|²)/D. Integration by parts gives a second estimator with correction +|∇R|²/D under the **new** density. The two formulas agree in expectation, not configuration by configuration.

[Training and validation](https://github.com/jjoshua2/open-problems/actions/runs/49416888189) used the frozen bf2 state, a regularized quadratic update from 40 × 640 training configurations (seed 102743) and no subsequent fitting. The earlier check failed during tracing of a NumPy array. The corrected test converts the frozen arrays to JAX before tracing. On three configurations the maximum discrepancy in local energy was below 4.9e-14 Ha/electron. The angular state has 1,020 fitted coefficients, 21 more than bf2. Its [archive](angular.npz) has SHA-256 `bea4cb4d270f688646122f4753b339494c970de16f6f1605e6cbe32da088cde5`.

## Fresh comparisons against bf2

| Estimator | Seed 609183 | Seed 327048 | Equal-weight mean ± propagated SEM |
|---|---:|---:|---:|
| Local energy | −0.451 | −0.803 | −0.627 ± 0.122 |
| Integration by parts | −0.484 | −0.720 | −0.602 ± 0.114 |

Values are changes in microhartree per electron from the same two sets of 32 × 512 samples. The local energy is primary. The second row is a correlated cross-check and adds no independent samples. The standard error from the scatter of just two local estimates is 0.176. The paired chain bootstrap interval for the difference between estimators includes zero.

The importance weights showed slow mixing despite high overlap (0.985–0.987). Their bulk split R-hat was 1.295–1.313. The local difference influence had bulk R-hat below 1.004 and folded R-hat up to 1.021. Treat this estimate as preliminary. The [combined experiment](../combined-results) tests whether these coefficients still help on a different base with spin exchanges.

Run `python analyze.py` and `python mixing.py` here to reproduce [the estimates](summary.json) and [mixing diagnostics](mixing.json). From the parent directory, run `python angular.py 102743`, `python check_angular.py` and then `python angular.py` with each test seed. For exact evaluation, copy the archived angular.npz to that directory in place of a retrained file.

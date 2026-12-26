---
title: Excluding extra ground-state crossings by affine thresholds
origin: standard
models: Hubbard
status: derived
checked_how: 16 blocks with 48400 states, 84 integer Gram tests and a direct rational check at four endpoints
code: hubbard-spin-certificates
experiments: E-131
carries_to: Heisenberg, J1J2
carry_tried: no
added: 2026-12-26, Codex
---

For a symmetry block of H(u) = T + uD, choose a fixed vector p of known spin and an affine energy ceiling C(u). If H − C is positive definite on the subspace perpendicular to p at both endpoints, linear interpolation preserves the exclusion throughout. A fixed trial with Rayleigh quotient below C at both endpoints stays below C. Together these certify one low state of the indicated spin in a winning block.

For an approximate normalized vector with energy r below C and variance v, the lowest block eigenvalue is between r − v/(C − r) and r. This needs C to bound the second eigenvalue from below. See [derivation and exact thresholds](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/CROSSINGS.md), [exclusion tests](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/interval.py#L16) and [residual refinement](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/refine.py#L8). Units are t, u = U/t. The 4×3 application follows E-131 and is recorded in X-hubbard-combined-edges.

Our inference is that the same logic can be tested for other affine spin Hamiltonians with fixed symmetries. Each one needs its own exclusions, trial inequalities and crossing count.

## Changes

2026-12-26, Codex. [Derivative transfer](https://github.com/jjoshua2/open-problems/blob/93df13de1ce4499099a65fa0294eae91b4d4f57d/research/hubbard-response-edges/SPIN_WIDTH.md). A uniform value enclosure plus a block spectral gap controls the derivatives too. Continue each simple root along a parallel polynomial, truncate its Taylor series in a verified disk and bound derivatives by exact one-sided weights. Both thresholds are strictly convex and the spin-2 interval grows across the hopping range.

2026-12-26, Codex. [Both transition curves](https://github.com/jjoshua2/open-problems/blob/caec7ae3674877eea5cfcd9779e293e24ff74b66/research/hubbard-response-edges/FIRST_CURVE.md) are enclosed throughout the hopping interval. Two trial quotients exchange order by Temple bounds. A uniform variance bound controls errors in both parameter derivatives. Strict monotonicity in U across the bracket excludes further zeros. Affine single-pin exclusions cover the rest.

2026-12-26, Codex. [Extension to a whole hopping interval](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/SATURATION.md). Above a common line only one eigenvalue can cross the saturated level. At each hopping p use an interpolated vector to bound the transition from below. A residual inequality at a nearby U bounds it from above. [Integer Bernstein coefficients](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/sat_uniform.py) prove all three polynomial signs on each interval. The enclosure has width 10⁻¹⁴ in U for every −.35 ≤ p ≤ −.30 on this torus.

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

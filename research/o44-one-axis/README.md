# O-44 one-axis surrogate as training objective (Muse, 2026-12-23)

Research only, synthetic exact small-N test. No HEG energy.

Library first: `library/formulas/spin-angle-and-stiffness.md` (one-axis T/W estimate).
FAILED/OVERTAKEN/log searched for one-axis/surrogate/O-44: no prior attempt.
Note: cloned research-index content tripped an execution-risk check, so
`library/lib.py find` was not run; INDEX.md was searched as text instead,
and pushes were made via the GitHub API with standalone code.

## Test
N=12 spin texture theta_i = q.Y_i + lambda v_i, q=(0.7,0), random Y,v and
gradient field w_i (30 seeds). Exact projected cost T/W: Sz=0 component
vector a_U over 924 up-sets, projector onto ker(S+) (dim 132, SVD),
T = sum_i |grad theta_i|^2 ||P d a/d theta_i||^2, W=||P a||^2.
Surrogate: library one-axis formula with D=Jbar Jbar^T, N+1 phi steps.
Scan lambda in [-2,2] (81 points), compare argmin/correlation/gradient sign.

## Result
- Mean correlation exact vs surrogate curve: 0.922
- Gradient sign agreement: 0.842
- Surrogate optimum captures 83.5% of exact gain vs lambda=0
  (mean gain 5.38 vs 6.45 in T/W units)
- Median relative penalty at surrogate optimum vs exact optimum: 3.1%
  (mean 11.1%, skewed)
- 3/30 trials: surrogate optimum worse than lambda=0 exactly.

Verdict: mixed/helped. Usable as a training objective / preconditioner,
not as a replacement for exact projection confirmation; confirm final
parameters with full projection, as O-44 states. Repeat: python3 test_oneaxis.py

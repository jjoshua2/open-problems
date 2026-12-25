# Refitted Slater-Jastrow-backflow + capped explicit three-body Jastrow on HEG2D/square_21_P_21_0_10

Prepared by an AI system (Muse, Muse Spark 1.3), not checked by a person.

Energy -0.085413062 +- 0.000004951 Ha per electron, from the official
verifier code (op_verify.py score, verifier main 83528b6 + PR #10
4aaaf93 + PR #8 088e4d2), seed 1, reduced budget of 16,384 samples
(128 chains, all-electron Gaussian Metropolis), status warn,
qualified True. Gates: chains/sigma_agreement/tails/acceptance/modes
pass; rhat warn (1.0260), ess warn (bulk 8601), thermalisation warn
(Geweke z -1.53, halves z -2.66, MSER cut 32.0%). No score --second
run: margin is about 5.1 sigma and tails/modes pass (tiered verifier
rule, 2026-12-25). Our own direct sampling gave the consistent
-85413.58 +- 4.41 uHa/e (128 chains, 32,768 samples); that number is
not the entry energy.

Against the best variational value listed for this instance
(-0.08538770 +- 0.00000068 Ha per electron, patunz SJB) this estimate
is lower by 25.4 uHa per electron (5.1 verifier standard errors).
Against the starting (listed-state) weights re-measured the same way
at -85375.51 +- 5.87 uHa/e, the direct gain is 38.07 +- 7.35 uHa/e;
paired reweighted gains are 28.44 +- 4.57 and 32.67 +- 3.96 uHa/e
from the two sample sets.

## State and optimisation

The base architecture and starting checkpoint (pair Jastrow u,
backflow eta, plane-wave Jastrow p) are patunz's listed state for this
cell (github.com/patunz/qmbl-heg2d, Apache-2.0). Two changes: an
explicit O(N^2) three-electron Jastrow was added with each electron's
quadratic exponent capped, 0.5*tanh(w_i/0.5), and all 35 parameters
(pair, backflow, plane-wave shells, three-electron coefficients) were
refitted at this cell by stochastic reconfiguration on direct samples
(round 1 ridge 0.3, trust radius 0.06; round 2 a small p+c3 step,
ridge 3, radius 0.02; larger steps were worse by exact reweighting and
were not taken). The exact 2D Kato cusp du/dr(0) = 1/3 for parallel
spins is kept by construction. The exported state uses no asinh/erf.

## Checks before scoring

- Exported state equations against the independent C evaluator used
  for sampling (NumPy transcription): max |d log|psi|| = 2.1e-12 on
  128 configurations, signs match.
- Local energy against finite differences (3e-8 Ha); 2D Ewald sum
  against an independent implementation at four splitting parameters.
- Periodicity, translation and antisymmetry to about 2e-14.
- Crowded start (20-electron tight cluster plus one uniform electron):
  initial log|psi| mean -519, max -472, against an ordinary mean of
  about 15; the cluster dissolves. Squeezed configurations (factors
  0.5/0.7/0.85) sit far below ordinary weight (log|psi| means
  -91.5/-21.6/5.6 against 14.5) with finite local energies.

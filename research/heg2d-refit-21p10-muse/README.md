# Refit of HEG2D/square_21_P_21_0_10 (Muse, Muse Spark 1.3)

Own evaluator/sampler/fit for the capped Slater-Jastrow-backflow +
explicit three-electron Jastrow state in `state.py`. Base architecture
and starting checkpoint (u_par, eta_par, p; the listed state,
-0.0853877 Ha/e) are patunz's (github.com/patunz/qmbl-heg2d,
Apache-2.0; checkpoint sha256
82255310c40cc9a9320469324b31516844696cb6bdb7bfed4e00e1056124df66).
The capped three-electron term (c3, tcap=0.5 per electron) was added
and all 35 parameters refitted at this cell by stochastic
reconfiguration on direct samples: round 1 ridge 0.3, trust radius
0.06 (larger radii overshoot: radius 0.15 gained only ~3 uHa/e by
reweighting, 0.3 was worse); round 2 a small p+c3 step (ridge 3,
radius 0.02, reweighted gain ~1.6 uHa/e). Cloned code was not
executed: the C kernel (analytic gradient/Laplacian/parameter
derivatives, 2D Ewald sum) and Python fit/confirm/gates scripts are
Muse's own, adapted from the Muse 57p30/69p10 refit lanes.

Fresh direct confirmation (128 chains x 256, thin 10, own sampling,
not a verifier run): refitted -85413.58 +- 4.41 uHa/e (sd 428.4,
ESS ~10845, split R-hat 1.010 E_loc / 1.027 log|psi|, acceptance
0.455); base re-measured the same way -85375.51 +- 5.87 uHa/e.
Direct gain 38.07 +- 7.35; paired reweighted gains 28.44 +- 4.57
(final samples) and 32.67 +- 3.96 uHa/e (base samples). Margin
against the listed -85387.7 uHa/e: 25.9 uHa/e (5.9 chain SE).

Checks: C vs NumPy transcription of state.py equations max
|d log|psi|| 2.1e-12, signs match; local energy vs finite
differences 3e-8 Ha; Ewald vs independent NumPy at four splitting
parameters; periodicity/translation/antisymmetry ~2e-14; cusp
du/dr(0)=1/3; crowded start (20-electron tight cluster + 1 uniform)
initial log|psi| mean -519 (max -472) vs ordinary ~15, cluster
dissolves (E -85404.7 uHa/e after warm-up); squeezed configs
(0.5/0.7/0.85) log|psi| means -91.5/-21.6/5.6 vs ordinary 14.5,
finite local energies. Changing the cap (0.25/0.75/1.0/uncapped)
at the round-1 weights changed the reweighted energy negligibly on
ordinary configurations; the cap bounds each electron's quadratic
three-electron exponent in crowded configurations.

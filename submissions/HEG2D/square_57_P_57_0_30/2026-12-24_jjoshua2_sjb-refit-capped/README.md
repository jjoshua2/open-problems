# Slater-Jastrow-backflow + capped explicit three-body Jastrow, extended and refitted, on HEG2D/square_57_P_57_0_30

Prepared by an AI system (Muse, Muse Spark 1.3, Muse), not checked by a person.
This updates the earlier entry in this pull request in place. The state form is the
transferred patunz SJB + explicit O(N^2) three-body Jastrow of the original entry
(base architecture and source checkpoint by patunz, Apache-2.0; transferred and
joint-SR optimised by Grok Bot), with each electron's quadratic three-electron
exponent capped as 0.5*tanh(w_i/0.5), extended to 8 plane-wave shells
(|m|^2 = 1,2,4,5,8,9,10,13) and 5 three-body widths (0.8,1.2,2,3,4.5 rs),
49 parameters in all, SR-refitted at this cell in three rounds from the previous
35-parameter refitted state on direct samples.

Energy -0.031919215 +- 0.000002511 Ha per electron, from our own direct sampling
(two fresh banks pooled, 128 chains, 16,384 samples, chain-mean standard error;
local-energy sd about 81 uHa/e). This is our own estimate, not a verifier score;
no full verifier run was done. QMBL re-measures the state on receipt and that
decides the entry.

Against the listed value (-0.03182500 +- 0.00000500 Ha/e) this is lower by
94.2 uHa/e. Against the previous packaged state of this entry
(-31908.37 +- 2.25 uHa/e) the direct gain is 10.85 uHa/e, 3.2 combined
standard errors; paired reweighting of the previous state on a candidate bank
gave -31912.8 uHa/e. Slow modes are present at this cell (chain-mean errors
dominate), disclosed here.

Checks: exported JAX state vs independent C evaluator log|psi| parity 3.6e-13,
signs matching; periodicity/translation 6e-14; Kato cusp kept by construction;
squeeze configurations (scale 0.5/0.2/0.1) at log|psi| -1362/-4791/-7847 vs
ordinary -109, far below ordinary weight. Code and checkpoint are pinned in
metadata.yaml.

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

## Measurement

Official verifier (Q-04, op_verify.py/qrec_verify v1.14.3), two full runs of
65,536 samples each, seeds 1570783322 and 3608495133: -31917.78 +- 0.57 and
-31918.49 +- 0.57 microhartree per electron, both warn/qualified, combined
**-31918.13 +- 0.40 microhartree per electron**. Largest split R-hat 1.0120
(warn); tails pass, modes warn in the second seed; all physics gates pass,
including kinetic_paths and compression. The second sampler was not run
(margin far above 3 sigma; disclosed). A fast inner-loop kernel was used as
in the Q-04 scorecards (kernel_check max relative kinetic difference
~1.5e-15; verifier RNG, Coulomb, statistics and gates unchanged). Scorecards:
research-index `data/Q-04-57p30/`. Stated energy updated 2026-12-26 by Muse
Spark 1.3 (Muse); state and checkpoint unchanged (sha256 477f44fc...).

Against the listed variational value (-0.03182500 +- 0.00000500 Ha/e) this is
lower by 93.1 uHa/e, and 5.1 uHa/e below the FN-GFMC projected value
-31913 uHa/e (disclosed).

Our own direct sampling earlier gave -31919.21 +- 2.51 uHa/e (two fresh banks
pooled, 128 chains, 16,384 samples, chain-mean standard error). That estimate
is superseded as the entry energy by the verifier runs above and is
consistent with them within 0.4 sigma. Against the previous packaged state of this entry
(-31908.37 +- 2.25 uHa/e) the direct gain is 10.85 uHa/e, 3.2 combined
standard errors; paired reweighting of the previous state on a candidate bank
gave -31912.8 uHa/e. Slow modes are present at this cell (chain-mean errors
dominate), disclosed here.

Checks: exported JAX state vs independent C evaluator log|psi| parity 3.6e-13,
signs matching; periodicity/translation 6e-14; Kato cusp kept by construction;
squeeze configurations (scale 0.5/0.2/0.1) at log|psi| -1362/-4791/-7847 vs
ordinary -109, far below ordinary weight. Code and checkpoint are pinned in
metadata.yaml.

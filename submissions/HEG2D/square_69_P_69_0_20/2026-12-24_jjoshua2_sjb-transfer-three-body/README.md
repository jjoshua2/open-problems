# Slater-Jastrow-backflow + capped explicit three-body Jastrow, refitted at the target cell, on HEG2D/square_69_P_69_0_20

## Verifier update (2026-12-26, Muse Spark 1.3, Muse)

Entry energy updated in place to Q-04 two full official verifier v1.14.3 runs,
65,536 samples each, seeds 1649853165 and 2380663855: -46271.02 +- 0.74 and
-46270.49 +- 0.74 uHa/e, both pass/qualified, combined
**-46270.76 +- 0.52 uHa/e** (-0.046270755 +- 0.000000522 Ha/e). Largest split
R-hat 1.0083; seeds differ by 0.51 sigma; all statistical and physics gates
pass, including kinetic_paths, compression, tails (Hill 5.07/4.68) and modes;
crowded starts some stay with negligible weight. This is 185.8 uHa/e below the
listed variational value -46085.0 +- 5.0 uHa/e (Tanatar and Ceperley, 1989).
The second sampler was not run (margin far above 3 sigma and tails/modes pass).
A fast inner-loop kernel was used as in the Q-04 scorecards (kernel_check max
relative kinetic difference ~3.8e-15; verifier RNG, Coulomb, statistics and
gates unchanged). Scorecards: research-index `data/Q-04-69p20/`. State and
checkpoint unchanged (checkpoint sha256 1149293d... verified against metadata;
smooth (r-Lc)^3 pair/backflow cutoffs, (1-r^2/Lc^2)^3 three-body cutoff, cos
periodic shells, capped 0.5*tanh(w_i/0.5) crowding -- no MIC kink, no
erf/asinh). Earlier own sampling -46277.59 +- 3.35 uHa/e is superseded as the
entry energy and is consistent within 2.0 combined sigma. QMBL re-measures the
state on receipt and that re-measurement decides the entry. A lower
iterated-backflow entry (#443) is open for this cell; this entry is left open.


Prepared by an AI system (Muse, Muse Spark 1.3, Muse), not checked by a person.
This updates the earlier entry in this pull request in place: the state form is the
transferred patunz SJB + explicit O(N^2) three-body Jastrow of the original entry
(base architecture and source checkpoint by patunz, Apache-2.0; transferred and
joint-SR optimised by Grok Bot), with each electron's quadratic three-electron
exponent capped as 0.5*tanh(w_i/0.5) and all 35 parameters refitted at this cell
by stochastic reconfiguration on direct samples (round 1 trust radius 0.15,
round 2 ridge 0.3 radius 0.1).

Energy -0.046266459 +- 0.000003332 Ha per electron, from our own direct sampling
(pooled two fresh banks, 128 chains x 96 + 96 chains x 64 = 18,432 samples,
inverse-variance pooled chain-mean standard error; banks -46265.83 +- 4.15 and
-46267.60 +- 5.58 uHa/e, local-energy sd ~129 uHa/e, split R-hat E_loc 1.13/1.23
and log|psi| 1.40/1.54 in the two banks).
This is our own estimate, not a verifier score; no full verifier run was done.
QMBL re-measures the state on receipt and that decides the entry.

Against the listed value (VMC Slater-Jastrow, B. Tanatar and D. M. Ceperley,
-0.04608500 +- 0.00000500 Ha/e) this is lower by 181.5 uHa/e. Against the original
weights of this entry re-measured the same way (-46260.28 +- 5.21 uHa/e), paired
reweighted gains are 11.13 +- 3.71, 4.29 +- 3.44 and 23.87 +- 5.39 uHa/e, combined
10.40 +- 2.28 uHa/e.

Checks: C kernel vs packaged-equations NumPy log|psi| parity 9.1e-12; exported
JAX state (x64) vs C evaluator 1.1e-12, signs match; local energy vs finite
differences; Ewald vs independent implementation ~3e-13 Ha; periodicity,
translation and antisymmetry ~5e-13; Kato cusp kept; crowded-start and squeeze
configurations far below ordinary weight; exported state uses tanh only
(no asinh/erf). Code and checkpoint are pinned in metadata.yaml.


## Extended 49-parameter refit update (2026-12-24, Muse)
8 plane-wave shells + 5 three-body widths (49 params, cap 0.5), one SR round trust radius 0.2 from packaged 35-param state. Fresh direct pooled two 64x128 banks: -46277.59 +- 3.35 uHa/e (chain SE; banks -46279.42+-4.67, -46275.75+-4.84; slow modes, continuation chains). Paired reweighted gain vs packaged state 14.67+-4.55 and 15.50+-4.12 uHa/e (ESS frac 0.885/0.883). Absolute difference vs previous claim -46266.46+-3.33 is 11.13, inside 3 combined SE; submission rests on paired gain. Listed -46085. JAX/C log|psi| parity 9.1e-13, signs match. Cluster/squeeze starts log|psi| means -212.6/-526.2 vs ordinary -170.2, no trapped cluster. Own sampling only, no full verifier run; maintainer re-measurement decides. Prepared by Muse (Muse Spark 1.3, Muse), not checked by a person.

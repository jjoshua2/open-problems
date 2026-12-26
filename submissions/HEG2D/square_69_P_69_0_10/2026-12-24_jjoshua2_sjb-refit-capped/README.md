# Refitted Slater-Jastrow-backflow + capped explicit three-body Jastrow on HEG2D/square_69_P_69_0_10

Prepared by AI systems under the account owner's direction (incl. Muse Spark), not checked by a person. Stated-energy update 2026-12-26 prepared by Muse Spark 1.3 (Muse) at the account owner's direction; not checked by a person. This updates the earlier entry in this pull request in place.

Stated energy (updated 2026-12-26): Q-04 two full official verifier v1.14.3 runs, 65,536 samples each, seeds 1266086287 (-84758.91 +- 1.60 uHa/e, pass/qualified) and 3344901506 (-84760.89 +- 1.50 uHa/e, pass/qualified), combined **-84759.96 +- 1.10 uHa/e** (`energy_per_site: -0.08475996366866848`, `sigma_per_site: 1.0965521872378277e-06`), largest R-hat 1.0072, seeds differ 0.90 sigma, **640.0 uHa/e below listed variational -84120** (Tanatar & Ceperley 1989). All statistical and physics gates pass in both runs, including kinetic_paths, compression, tails (Hill 3.51/4.41) and modes; `claim_ready` is true in the Q-04 combine. The second sampler was not run (disclosed; margin far above 3 sigma, tails/modes pass). A fast inner-loop kernel was used as recorded in the Q-04 scorecards (kernel_check max relative kinetic difference about 2e-14); the verifier's RNG, Coulomb energy, statistics and gates are unchanged. State/checkpoint unchanged (checkpoint sha256 b5dbb92c...). The own-sampling measurement below is superseded as the entry energy, consistent within 0.1 sigma. Scorecards: research-index `data/Q-04-69p10/`.

## Superseded own-sampling measurement

Energy -0.084759273 +- 0.000005834 Ha per electron, from our own direct sampling
(128 chains, 16,384 samples, chain-mean standard error; local-energy standard
deviation 252.7 uHa/e, effective sample size about 2,562, split R-hat 1.066 for
the local energy and 1.156 for log|psi|, Metropolis acceptance 0.450).
This was our own estimate, superseded as the entry energy by the Q-04 verifier
runs above; QMBL re-measures the state on receipt and that re-measurement decides.

Against the best variational value listed for this instance
(-0.08412000 +- 0.00003000 Ha per electron, Tanatar & Ceperley) this estimate is
lower by 639.3 uHa per electron. Against the original weights of this entry,
re-measured the same way at -84462.26 +- 18.36 uHa/e, the direct gain is
297.01 +- 19.27 uHa/e; paired reweighted gains are 310.70 +- 33.66 and
309.31 +- 18.06 uHa/e from the two sample sets. Against the energy previously
stated in this entry (-84511.33 +- 18.61 uHa/e, a short 4,096-sample light
estimate whose R-hat gate failed) the gain is 247.9 uHa/e.

## State and optimisation

The base state is the transferred patunz Slater-Jastrow-backflow architecture
with the explicit O(N^2) three-body Jastrow of the original entry (base
architecture and source checkpoint by patunz, github.com/patunz/qmbl-heg2d,
Apache-2.0; transferred and joint-SR optimised by Grok Bot). Two changes:
each electron's quadratic three-electron exponent w_i now enters capped,
0.5*tanh(w_i/0.5), and all 35 parameters (pair Jastrow, backflow, plane-wave
Jastrow shells, three-body coefficients) were refitted at this cell by
stochastic reconfiguration on direct samples (three rounds, trust radii
0.65/0.1/0.03; larger later steps and larger caps were worse by exact
reweighting and were not taken). The exact 2D Kato cusp du/dr(0) = 1/3 for
parallel spins is kept by construction. Packaged code was read as text and
the evaluator/sampler/fit reimplemented from the state equations; parity
against the packaged equations is 7.8e-12 in log|psi|.

## Checks before scoring

- Exported JAX state against the independent C evaluator used for sampling:
  max |d log|psi|| = 8.0e-13 on 128 configurations, signs match. No asinh or
  erf operation in the export.
- Local energy and parameter derivatives against finite differences; 2D Ewald
  sum against an independent implementation at three splitting parameters
  (agreement about 5e-13 Ha; one-electron Madelung -1.95013246/L).
- Periodicity, translation and antisymmetry to about 3e-13.
- Crowded starts (20-electron tight cluster, with uniform or shell remainder,
  32 chains each): first log|psi| means -180 and -782 against an ordinary
  mean of 332; clusters dissolve toward ordinary weight, none trapped.
  Squeezed configurations (factors 0.5/0.7/0.85) have log|psi| means
  -619/15/252 against ordinary 332, with finite local energies.
- Kinetic forms on the confirmation samples: Laplacian form
  13832 uHa/e, gradient form 14029 uHa/e, difference -197 +- 172 uHa/e
  (chain-mean SE; heavy-tailed, so this is a weak check).

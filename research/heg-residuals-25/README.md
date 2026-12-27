# Three-wave tests at rs = 40

**[Follow-up with wider 2D and 3D fits](followup/README.md)** reports paired gains of 0.787 ± 0.015 and 0.436 ± 0.014 µHa/e over the same two parents. It includes direct sampling, matched spin controls and the status of the separate harmonics.py verification. This page preserves the first experiment.

These are paired research estimates on two specific finite cells. Lower energy is better.
The difference is candidate minus its own frozen parent, in µHa per electron.
The [original entries](inputs.json) have unchanged weights and source. Neither
candidate has a full qualifying pair or an official measurement.

| Cell and proposed state | Held-out draws | Weighted local energy plus gradient cost | Direct local-energy difference |
|---|---:|---:|---:|
| [21 polarized electrons, square](harmonics.py) | 196,608 | −0.433 ± 0.018 | −0.421 ± 0.059 |
| [14 electrons, cubic, 7+7](candidate3.py) | 143,360 | −0.066 ± 0.015 | −0.062 ± 0.053 |

The counts are draws from independently seeded Markov chains. Draws within a chain can be correlated.
Both columns use the same configurations. Error bars are one estimated standard error
across chains within each run, combined with weights proportional to the number of draws.
They omit systematic error. The 3D runs vary more than those errors would suggest
(Cochran Q = 8.83 on 3 degrees of freedom, descriptive p = 0.032). The direct
cross-check is inconclusive. Treat 3D as a lead. See [all estimates](evidence/aggregate.json).

## What changed physically

The corrections multiply the wavefunction by exp(U), where U is a smooth tanh
of a centered combination of periodic observables. This preserves signs, nodes,
translations and like-spin exchange symmetry. The correction is bounded by one
in absolute log amplitude. The underlying two-body cusp coefficient is unchanged.

For a reciprocal integer vector h define rho(h) as the sum of exp(i k·r) over
electrons, with weights 1 for charge and ±1 for spin. The two-body features are
averages of |rho|²/N over the shell. For a closed triple a+b+c=0 use

```
[Re(rho(a) rho(b) rho(c)) - |rho(a)|² - |rho(b)|² - |rho(c)|² + 2N] / N^(3/2).
```

The subtraction leaves three distinct particle indices. For charge-spin-spin
the first factor carries charge and the other two carry spin. Average over
all symmetry-related triples. Closure cancels the phase of a common translation.

* **2D.** The first four shells alone predicted fluctuations worse than the
  training mean on the discovery split. The broader scan highlighted squared
  lengths 16, 18, 20, 25, 26 and 29. A closed triple of lengths squared
  (20,25,25) retained a signal after projecting out these six powers.
  One example is (−5,0), (2,−4), (3,4). The absolute determinant is 20.
  The near-equilateral alternative (18,29,29) has determinant 21 and
  little independent signal in the exploratory comparison. This suggests
  a finite-box correlation worth testing across cell shapes. It cannot
  establish vacancies, long-range order or a thermodynamic phase.
* **3D.** The spin power at squared length 4 failed to transfer reliably.
  Of 35 exploratory correlations, charge triples (4,6,6) and (8,8,8)
  and charge-spin-spin (8,8,8) cleared 2.5 chain errors in the same direction
  on both exploratory seeds. Some charge correlations already appear in
  the parent. The change tests their relative weighting and a mixed-spin term.
  The selection was exploratory, with no multiplicity-adjusted discovery claim.

## Holdout design

| Cell | Seeds | Role | Moves | Chains × draws | Thinning | Burn-in |
|---|---|---|---|---:|---:|---:|
| 2D | 390251 | fit | all | 64 × 256 | 12 | 2,000 |
| 2D | 390252 | test six powers, explore triples | all | 96 × 512 | 12 | 2,000 |
| 2D | 390253 | frozen seven-term check | one | 64 × 1,536 | 21 | 42,000 |
| 2D | 390254 | frozen seven-term check | all | 96 × 1,024 | 21 | 2,000 |
| 3D | 510253, 510254 | explore and fit | all | 64 × 256, 96 × 512 | 14 | 2,000 |
| 3D | 510251 | JAX trajectory, native replay | all | 64 × 192 | 10 | 2,000 |
| 3D | 510255 | frozen check | one | 64 × 1,024 | 14 | 28,000 |
| 3D | 510256, 510257 | follow-up after disagreement | all | 64 × 512 each | 14 | 2,000 |

The 2D fit used seed 390251. Seed 390252 was also inspected before choosing
the triple and is excluded from the final estimate. The 3D fit used 510253 and
510254 only. Seed 510251 was generated early and reserved for testing.
The two follow-ups used the same frozen parameters. Their evidence files
mark `confirm: false` because they were added after the first comparison.
No energy-dependent stopping or removal of outliers was used.

The frozen 2D energy changes were −0.409 ± 0.023 and −0.457 ± 0.028.
The seven-term capped refit beat the original six-power fit by 0.147 ± 0.009
on average. Both the coefficients and the cap changed, so this difference
does not isolate the effect of the triple. Every time half and every
leave-one-chain-out calculation favored the seven-term candidate over the
parent. The largest split R-hat across energy, log amplitude, tilt and paired
influence on the two runs was 1.008. Importance-weight effective fractions
exceeded 99.4%. This measures overlap only. Chain ESS is reported separately.

The 3D changes were +0.034 ± 0.049, −0.074 ± 0.022, −0.029 ± 0.035 and
−0.122 ± 0.031, in table order. Seed 510251 has log-amplitude R-hat 1.045.
The sign of the change flips between halves on 510251 and 510256.
See the [per-seed evidence](evidence/) for all checks.

## Estimation and checks

For a real parent with local energy E_L and smooth periodic log tilt U,
integration by parts gives the trial energy as the normalized weighted
mean of E_L + |grad U|²/2 under the parent, with weights exp(2U).
The direct estimator instead uses E_L − grad log|psi|·grad U −
(lap U + |grad U|²)/2. Both subtract the same unweighted baseline.
Finite self-normalized estimates have ratio bias. No cross-seed comparison
of rounded absolute energies enters the differences. The chain-level
influence calculation includes both the random denominator and covariance
with the parent. No training sample enters the final estimates.

The fits use 2 Cov(feature,E_L) and the mean inner products of feature
gradients as a regularized quadratic approximation. Both formulas for
the final energy difference evaluate the actual frozen correction.
[Derivative checks in 2D](evidence/check-candidate.json) and
[3D](evidence/check-candidate3.json) compare analytic values, gradients
and Laplacians with JAX and check signs and symmetries on 32 configurations each.

All native runs use FP64 and the verifier's Ewald potential. The pinned
2D code handles the cap. [The 3D extension](fast/kernels/modes51.cpp)
adds the six extra backflow parameters and both types of bispectrum to
the older modes kernel. On 256 spread configurations per state, maximum
absolute differences against isolated packaged autodiff kinetic energies
were 1.67e-16 and 7.78e-16 Ha total. See [2D](evidence/390251.json) and
[3D](evidence/510253.json) for phase, amplitude, finite-difference and residual
checks. The experiment's native kernels are never loaded by the verifier.
The exploratory dense Hessian evaluation for 510251 was stopped for cost.
The saved JAX trajectory was replayed with the checked native derivatives.

[The injection replay](injection.py) keeps the original configurations and
freshly computed kinetic paths fixed and adds alternating ±1 µHa/e to copies
of the stored values. It exercises the original gate with a 1e-5 Ha total
test uncertainty. The old gate passed both replays. The new advisory reported
1 µHa/e RMS for each. The extra eight doubled-step evaluations disagreed
with the altered values by 0.9998 and 1.0005 µHa/e RMS, versus 0.00071 and
0.00180 against fresh autodiff. Neither unmodified vector triggered a follow-up.
See the [2D](evidence/390251-injection.json) and [3D](evidence/510253-injection.json)
controls. The injected vectors are synthetic and never enter a measurement.

## CPU cost and controls

The [default 2.5 report](evidence/bench-diag.json) took 3.35 ms and 3.00 ms of
median CPU time for the two 256-position cross-checks. With 2,048 retained
positions the optional mode took 305 and 311 ms. `bench_diag.py` times just
the analysis after sampling and the existing kinetic checks. In the
[65,536-draw Slater controls](evidence/control.json) the new and old arrays
have identical hashes for both samplers. Seeds were 5 and 6 at 128 chains
and chunk size 32, with 2,000 and 20,000 burn moves respectively. Run
`python control.py 0` and `python control.py 1` for the same settings. Exact hashes
depend on the platform and JAX version.

[The harmonic version](harmonics.py) evaluates the same 2D correction by
recurring from the two fundamental phases per electron. The first trial,
a single projection onto the 22 vectors, made little consistent difference.
The recurrence reduced the [isolated correction](evidence/compact-check.json)
from 34.75 to 11.36 ms per 1,024 configurations in one CPU test. The
[complete log-amplitude call](evidence/full-cost.json) took 14.00 ms per 64
for the parent, 15.59 for the direct version and 14.90 for the recurrence.
These are warmed JAX measurements. A full verification also needs derivatives,
sampling and compilation. The peak difference in log amplitude was 1.78e-15
over 1,024 cases. The gradient and Laplacian of the correction agreed within
5e-18 on 32 configurations. Use `compact.py`, `bench_compact.py` and
`bench_full.py` to reproduce. A complete pair must use one exact source file
throughout. Do not pool scorecards from the two implementations.

Both [2D](evidence/probe2.json) and [3D](evidence/probe3.json) candidates,
and the [2D recurrence](evidence/probe-harmonics.json), passed the fixed-input
probe. These checks cover the listed symmetries and repeatability only.
The parent and candidate use the same checkpoint bytes. Identify them by
their **source digest as well as checkpoint**.

For a full 2D pair use **[harmonics.py](harmonics.py)** and the original #39
weights. Keep [candidate.py](candidate.py) as the direct mathematical reference.
In the isolated export path, 64 batches of 16 configurations took a median
[7.739 seconds](evidence/candidate-export.json) for the direct form and
[0.332 seconds](evidence/harmonics-export.json) for the harmonic form in five
warmed runs per module on the same three CPU cores. The largest absolute
difference in complex log wavefunction was 7.11e-15 on 1,024 configurations.
This 23× difference applies to that specific batch loop and CPU environment.
Do not extrapolate it to a full pair. Run the following after sampling to repeat
the export comparison in separate processes.

```bash
python bench_export.py candidate.py
python bench_export.py harmonics.py
python -c 'import numpy as n; print(n.max(n.abs(n.load("candidate-log.npy")-n.load("harmonics-log.npy"))))'
```

## Reproduce

Use Linux x86 with AVX-512, GCC with C++20 and libmvec, and the environment of
[research-stable 2.5](https://github.com/jjoshua2/verifier/commit/72f650077b96f8098e1c9b7b81d57251ea45caa5).
Set INDEX to the matching research-index worktree and run in this directory.
The helper reads pinned objects from Git or downloads by immutable commit
and checks SHA-256 before use. Use a scratch checkout for new outputs.
The two 256-draw parent screens use the instance snapshots of December 26.
A live instance can change, so `prepare.py --screens` checks its digest.

```bash
export JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$INDEX/verifier:$PWD/fast/kernels"
python prepare.py
python sample.py 39 390251 64 256 12
python sample.py 39 390252 96 512 12
python sample.py 39 390253 64 1536 21 --one
python sample.py 39 390254 96 1024 21
python sample.py 51 510253 64 256 14
python sample.py 51 510254 96 512 14
python sample.py 51 510251 64 192 10 --jax-walk
python sample.py 51 510251 64 192 10 --replay
python sample.py 51 510255 64 1024 14 --one
python sample.py 51 510256 64 512 14
python sample.py 51 510257 64 512 14
python cross.py 39 390251
python cross.py 51 510253
python report.py 39 390251
python report.py 51 510253
python injection.py
python bench_diag.py
python proposals.py validate
python triangles.py 390251 390252
python sc_triads.py 510253 510254 510251 510255
python closure.py 390253 390254
python closure3.py 510251 510255 510256 510257
python quality.py 390253 390254 510251 510255 510256 510257
python aggregate.py
python check_candidate.py
python check_candidate3.py
```

To refit separately, run `python proposals.py train`, `python closure.py train`
and `python closure3.py train` in a disposable copy, then regenerate with
`python package.py` and `python package3.py`. For the small integration tests
use `python prepare.py --screens`, `python screen.py 39`, `python screen.py 51`,
`python screen.py 39 candidate` and `python screen.py 39 harmonics`.
Both parent runs failed R-hat at 256 samples and passed all nine physics checks. The 2D parent screen preceded
the final optional triad column. The replay reports use the released analysis.
The [harmonic 2D candidate](evidence/390257-screen.json), seed 390257,
also passed all nine physics checks and failed R-hat at 256 draws. Chain
count, ESS and modes warned. The slower direct-form integration attempt
with seed 390255 was stopped for cost after 22 minutes. Its burn-in alone
took 306 s. A repeat of that same seed on the harmonic run's CPU cores
was stopped during burn-in. Neither attempt produced a scorecard. See the
[first log](evidence/390255-stopped.log) and [repeat log](evidence/390255-repeat-stopped.log).
Both attempts are excluded from the research estimates.
Treat all reduced runs as diagnostics.

For any future measurement, obtain the current instance and use a clean
directory. A full research run of the 2D candidate uses

```bash
python "$INDEX/verify.py" pair --instance-file "$CURRENT_INSTANCE" \
  --state jax:harmonics.py:build --params 39/params.npz \
  --chunk-size 4 --heg-residuals --max-hours 24 --dir new-2d-pair
```

The 3D hypothesis uses `candidate3.py` and `51/params.npz`. Keep the upstream
submission check separate. The original entries remain frozen.

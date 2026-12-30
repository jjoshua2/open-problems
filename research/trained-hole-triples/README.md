# Three-electron corrections on frozen trained checkpoints

**December 30, 2026 UTC. No new record or submission.** None of the five trained parents improved reliably. All five full replacements raised the measured energy. The earlier [finite-basis gains](../blind-triples/README.md) measured a different starting state with no triples. These checkpoints already contain correlations beyond doubles. Results here are paired research estimates, with several unreliable tails. They do not constitute QMBL verifier pairs.

[All 58 comparisons and warnings](comparison.csv) · [Source commits and weights](parents.json) · [Raw scores](measurements.json) · [Saved coefficient arrays](data) · [Job IDs](runs.json) · [Numerical logs](progress.json) · [Independent checks](crosschecks.json)

## Matched results

Positive means energy saved over the **same** sampled parent. Entries are gain ± one chain standard error in µHa/e for gas or millionths of t per site for Hubbard. Several comparisons reuse the same draws. The 58 rows are variants, controls and rechecks of five problems.

| Frozen parent | Full replacement | Connected only | One component | Density multiplier |
|---|---:|---:|---:|---:|
| [2D 18, rₛ=1](https://github.com/quantum-many-body-leaderboard/open-problems/pull/298) | −8819.24 ± 286.53 | −36.98 ± 2.90 | −296.23 ± 10.78 | −10.40 ± 0.99 |
| [2D 18, rₛ=2](https://github.com/quantum-many-body-leaderboard/open-problems/pull/299) | −3321.95 ± 492.27 | 4.58 ± 48.35 | 7.82 ± 65.45 | −14.02 ± 1.15 |
| [3D 14, rₛ=1](https://github.com/quantum-many-body-leaderboard/open-problems/pull/340) | −7715.73 ± 153.15 | −35.62 ± 5.36 | −235.59 ± 14.50 | −27.64 ± 0.74 |
| [3D 14, rₛ=2](https://github.com/quantum-many-body-leaderboard/open-problems/pull/602) | −1952.14 ± 62.11 | −48.74 ± 4.91 | −0.59 ± 0.19 | −22.70 ± 0.63 |
| [8×8, 25+25, U/t=8](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) | −950.51 ± 284.42 | −22.66 ± 10.05 | −201.62 ± 80.05 | −2139.49 ± 82.38 |

Every full-replacement point estimate was worse. Its loss can include noise from estimating many existing triple coefficients on a finite pilot sample. The multiplier avoids dividing by the free sea and also lost on every cell. On all five cells the sign-reversed multiplier raised the energy too. This rules out a simple sign change for that approximation at unit strength. These measurements cannot establish that three-body correlations are unimportant.

### Every nominally positive result was checked again

| Parent and direction | Initial | Fresh |
|---|---:|---:|
| #299 connected only | 4.58 ± 48.35 | −20.60 ± 6.12 |
| #299 one component | 7.82 ± 65.45 | −33.22 ± 5.06 |
| #602 reverse sign control for one component | 0.19 ± 0.19 | 0.20 ± 0.32 |

For the two #299 estimates, a single configuration accounted for 58% and 61% of the absolute linear signal on the first sample. The rechecks on 6,144 new draws each still had elevated leverage (19% and 11%). They share the same fresh sample. The #602 reverse sign control remained below one standard error on 6,144 independent draws. No pooled estimates or tuning against the fresh chains.

### Starting states and numerical checks

We chose the strongest indexed submitted checkpoints for these five compatible balanced closed shells. The 8×8 sector has a unique free sea per spin at 25 particles. An open shell would require specifying a reference inside a degenerate space. The study does not cover all trained states, larger cells, or all densities.

| PR | Entry ± SE | Held-out parent ± SE | Difference in combined SE | Effective samples for sea norm |
|---|---:|---:|---:|---:|
| #298 | -0.25867766 ± 0.00002331 | -0.25873936 ± 0.00006834 | 0.85 | 1850.7 |
| #299 | -0.27216840 ± 0.00000956 | -0.27212047 ± 0.00003326 | 1.39 | 94.5 |
| #340 | 0.56864850 ± 0.00000790 | 0.56862446 ± 0.00007048 | 0.34 | 6851.4 |
| #602 | -0.00856185 ± 0.00001373 | -0.00856738 ± 0.00003598 | 0.14 | 2187.5 |
| #421 | -0.91645200 ± 0.00007700 | -0.91658055 ± 0.00025615 | 0.48 | 12.3 |

- The #421 norm relied on roughly 12 effective samples out of 5,120. #299 also fell below the 200 threshold. Avoid interpreting a loss magnitude from those determinant estimates as a precise physical effect. Individual leverage flags also apply on #340 and some #602 variants.
- The identity between the bare two-path expression and the product plus mixed band correction passed to 7e−18. Independent gas Hamiltonian evaluation in the earlier JavaScript implementation and independent Hubbard column substitutions agreed with the Python quadratic energies to 1.5e−14 per particle or site after normalizing by the correction norm. These checks concern the algebra, not Monte Carlo convergence.
- The Ewald splitting check changed total potentials by less than 7e−12 Ha. The two 3D checkpoints passed direct automatic differentiation checks. Replaying all signed Hubbard hops for the density multiplier changed the parent local energy by at most 4.6e−8 t/site. The [4×4 Python regression](https://github.com/jjoshua2/open-problems/actions/runs/52658880514/job/162961952775) passed with the eigensolver and checkpoint loading blocked.

## What was measured

[Sampling](sample.py) hashes each original checkpoint before loading it. We used spin-balanced periodic states at Γ and binary64. Each gas ran 192 independent chains, 48 burn blocks of 12 proposals per chain and 96 retained blocks. Hubbard ran 96 chains, 48 burn blocks of 64 proposals and 80 retained blocks. The first third of chains estimated amplitudes. Other chains scored them. Seeds were 390000 + PR number. The fresh gas checks used 490000 + PR number, 96 chains and 64 retained blocks. Total retained draws were 81,408 initially and 12,288 fresh. Each chain started independently. The quoted errors condition on the frozen pilot, with a leave-one-chain-out jackknife for differences. They omit pilot variability, possible slow mixing and selection effects.

[Determinant calculation](project.py) projects the frozen wavefunction onto the free sea, direct opposite-spin pairs and selected triples using signed overlaps. It averages over spatial symmetries and spin exchange. The kinetic cutoff is 8 in 2D and 4 in 3D in units of half the squared momentum spacing, and 2.344 t in Hubbard. The triple supports contain 2,008, 8,616 and 2,128 determinants respectively. We keep particle and complementary hole paths, the mixed kinetic difference and exchange, with the gas screening shifts. The Hubbard paths use the tight-binding dispersion and unlike-spin interaction. A separate Hubbard control uses the effective coupling inferred from pairs.

- **Full** replaces the pilot estimate of the low-shell triples by the prediction, with all other parts of the trained state retained. **Connected only** adds just the momentum-dependent term to the trained state.
- **One component** replaces the scalar projection along the predicted triples vector, preserving orthogonal components. This exploratory [follow-up](scalar.py) tests whether noisy subtraction explains the losses.
- **Density multiplier** uses the pilot opposite-spin density covariance divided by twice the squared count of allowed single-spin lifts at that transfer. This is a first-order approximation for a direct pair coefficient. The [implementation](density.py) projects the connected term onto distinct-electron Fourier products, including both spin assignments. It uses all lattice stars or peripheral squared transfers up to 3 for gas. This direction retains only a fraction of the original vector. It is a different, overlap-independent test.

For an additive direction δ the sampled linear term uses δ/Ψ times the parent local energy. The quadratic term uses the finite determinant Hamiltonian and orthogonality. The relative norm is estimated through the free sea. The real multiplier uses the paired energy identity with the squared gradient in gas and signed squared hop differences in Hubbard. Full and reverse signs use fixed unit strength. No energy optimization or retraining.

The [decision rule](score.json) requires the parent within four combined errors, a positive gain larger than 1e−7 and three paired errors, and clean diagnostics. It flags a weak sea overlap, low effective sample count, a dominant norm weight or linear contribution and disagreement between sampled and analytic norms. No screen met the rule. No upstream verifier run was warranted. All five source PRs were still open at the original heads on the final comparison.

## Reproduce

From this directory, run `python3 audit.py` to check hashes, measurement linkage and the comparison table. The check needs only the standard library. The archived arrays named by PR contain the fitted determinant directions (`coef`) and the multiplier terms (`diag`). [Hashes](crosschecks.json) include the SHA-256 for each file. The `qualified` field there only describes the algebra check. The [comparison table](comparison.csv) records the energy gate separately.

For a complete rerun use a clean working copy and a separate parent checkout at the exact `pin` in [parents.json](parents.json). The pinned jobs used Ubuntu 22.04, Python 3.12, NumPy 2.2.6, SciPy 1.15.3, JAX 0.6.2, a C++ compiler for Hubbard and Node.js for the independent gas check. The raw sampled configurations are temporary Actions artifacts. The coefficients, estimates, sample hashes, seeds and code are preserved here. Regenerated configurations can differ between machines.

```sh
export CELL=299 SOURCE=/absolute/path/to/parent-checkout
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 MKL_NUM_THREADS=1
python sample.py
python project.py
mkdir -p fixed
cp direction.npz fixed/
python scalar.py
python density.py
```

The scripts write scratch results in the working directory. Save each result before the next script. For exact rechecks of #299 or #602, copy the corresponding archived `data/PR-coef.npz` to `fixed/direction.npz`, run `python fresh.py`, then `python repeat.py`. For #299 also use `python recheck.py`. Reproduction uses the same source and seed. It is not an additional independent sample.

**Runs.** [sample](https://github.com/jjoshua2/open-problems/actions/runs/52658880514) · [projection](https://github.com/jjoshua2/open-problems/actions/runs/52659379520) · [density](https://github.com/jjoshua2/open-problems/actions/runs/52659763393) · [scalar](https://github.com/jjoshua2/open-problems/actions/runs/52660040895) · [fresh](https://github.com/jjoshua2/open-problems/actions/runs/52659987681) · [cross](https://github.com/jjoshua2/open-problems/actions/runs/52660203155) · [repeat](https://github.com/jjoshua2/open-problems/actions/runs/52660356309).

**Next useful distinction.** Measure a residual that is orthogonal to correlations already present in the trained state. Use a reference with better overlap on Hubbard. A larger fit or another sign change on the same chains cannot establish transfer.

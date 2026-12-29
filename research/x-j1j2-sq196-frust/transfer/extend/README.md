# Does a second step improve the other first-order states?

[Results table](TABLE.md) · [Chain diagnostics](results.json) · [Transfer plan](../full/PLAN.md) · [Full verifier checks](../full/README.md)

## Findings

All six matched archived comparisons and all four exploratory screens gave lower point estimates with the quadratic state. Nine differences exceeded three nominal combined SE, with important exceptions to the reliability of those errors. Only pyrochlore 96 and 192 passed every primary diagnostic including the subgroup tail check. Neither resolved an improvement over the existing second-order result. Pyrochlore 108 had inconsistent starts, the original 256 host and shuriken 384 had heavy tails, and shuriken 216 had a subgroup tail warning. The mixed first-order controls also had a tail fit below 2 on 256 and 384. Do not treat this as ten new records.

**Best follow-up — shuriken 384.** The pilot residual penalty reduced both coefficients. The two new results were −0.43914688 ± 0.00003820 and −0.43924099 ± 0.00003590. Pooled **−0.43919394 ± 0.00002587** per site from 8,192 unweighted draws. The seed difference was 1.92 combined chain SE. The minimum pooled Hill fit rose from 1.12 to 2.43, with all subgroup fits above 2.24. Variance/site was 0.00132, but the largest draw still contributed 18.4% of the second seed's squared deviations. The two-seed error estimate is conditional on adequate mixing.

That is 5.15 nominal combined SE below the indexed −0.43899(3), a short verifier measurement that failed thermalisation. A stronger historical native estimate, [−0.43913(4)](https://github.com/jjoshua2/open-problems/blob/research-index/log/2026-12-24-X-pyrochlore-shuriken-Claude.md), is just 1.34 SE away. The new estimate is suitable for the research index, with no claim of a resolved gain over that earlier state. For a separate verification use [transferred.py](../transferred.py), [the frozen parameters](../checks/resid-shuriken_384-902071-weights.npz), [controls](../checks/resid-shuriken_384-902071.npz) and [instance](../instances/Heisenberg/shuriken_384_P.json). The parameters on both seeds are identical. The signed polynomial has t = 0.3599798114, s = 0.0252371566, m = −167.7295 and w = 1.6558. Full verification was not attempted for 384.

**The same penalty failed on pyrochlore 256.** On the stronger host the fitted step moved in the opposite direction. The result −0.49043810 ± 0.00009152 was only 0.48 combined SE below the indexed value. Both tail and variance tests failed, with Hill fits as low as 1.26. The training residual alone was a poor guard against rare events. See [residual.json](residual.json) for all four follow-up runs.

**Shuriken 216 remains inconclusive.** The independent [98,304-draw direct control](direct.json) gave −0.43953825 ± 0.00001291. The gain over the indexed value was 2.59 combined SE, and one seed's Hill fit was 1.92. The associated short-run native comparison was also unresolved. The diagnostic warnings in the original mixed samples stand.

Across all 28 quadratic holdouts, screens and follow-ups, 7,461 amplitude and 331 local-energy controls passed. Maxima were 1.20 × 10⁻¹⁰ in signed log amplitude and 2.34 × 10⁻¹¹ in local energy/site. The [119 switched first-order energy controls](control_checks.json) agreed within 6 × 10⁻⁹/site. The [post hoc node check](nodes.json) saw six alarms in 90 archived streams, all on the three affected stages and their same-seed replays. These do not constitute 90 independent trials.

## Comparisons

The primary experiment covers the **six remaining first-order spin pair entries** in the [archived lattice family](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/entry). Pyrochlore 64 and shuriken 96 had already been studied. In each comparison the pair matrix is fixed. A first-order state here is the archived switched exponential with a linear Lanczos factor near host nodes. The new state uses the signed polynomial described in the [parent study](../README.md). The 5% proposal coin affects sampling. Changing the polynomial changes the wavefunction.

* [prepare.py](prepare.py) checks each graph against the verifier and both archived bond tables. At 96, 108, 192, 216 and 384 the first-order and second-order pair matrices agree exactly. The newer pyrochlore 256 **has different weights**. Its row is a separate control. Only the original 256 matrix enters the matched test. The six pairs use 16 chains with equal numbers of stored and random starts. The mixed kernel uses 200 preparation sweeps, 128 target sweeps and two sweeps between measurements. The fresh seeds, counts and step sizes are in [confirm.sh](confirm.sh). The holdouts were fixed in [747a8a9](https://github.com/jjoshua2/open-problems/commit/747a8a9a0e4f397f927956b8642bd67659bd3277).
* [linear.py](linear.py) repeats the switched first-order factor using its earlier staged kernel. [rematch.py](rematch.py) measures the very same factor on a fresh seed with a 5% direct coin, 95% staged, under the same symmetric exchange law. Both controls have 400 target burn sweeps and thinning by two. The first-order staged component needs one fewer acceptance step. A matched-kernel control has one seed and different length from the two quadratic runs. The differences are unpaired, with quadrature errors. These are comparisons of energy, not timing benchmarks.
* We retained every draw. Standard errors take the maximum of chain means, blocking and autocorrelation estimates. Positive z means lower energy for the quadratic. Values on heavy-tailed or inconsistent chains are descriptive. The prespecified screening checks are in [PLAN.md](../PLAN.md). No correction for multiple comparisons. First-order gains alone cannot establish a new best when stronger second-order or multi-state results exist.

## Additional screens

The last four rows in the table are separate tests of previously explored *families*. [dirac.py](dirac.py) reconstructs the untrained triangular J₁–J₂ host at 100 sites and uses the archived t, m and q. It tests the kagome Dirac construction at 48, 108 and 192 sites using t = 0.2 and freshly estimated centers. Near-singular starts were common for the sharp kagome projector. For those three comparisons only, both orders use the same small symmetric perturbation of the pair matrix with off-diagonal RMS 10⁻⁴. This slightly changes the trial state and can break spatial symmetries. The first-order and quadratic states share this same perturbation. At 48 sites the comparison value is exact. At 108 and 192 use the research-index listed values, which can be stronger than the static instances used for bond checks. These are exploratory results. Larger Dirac lattices, Hubbard, and t-J are outside this six-entry comparison. The native solver supports at most 384 spins.

Each additional test fits the quadratic coefficients using an energy plus residual objective on 1,536 pilot samples, then measures the frozen result on two new seeds. The fitting projection is kept separate. No pilot, trimmed stream or importance-weighted estimate is counted as confirmation. The triangular control's initial launch had a cell dimension error before any first-order sampling. The reproduction code multiplies both lattice dimensions and the replay used the same inputs and seeds.

## Near-node residence with almost perfect mobility

On the affected seed 719493, each kagome size had one chain with large squared host-bond sum R above 10⁶ for every recorded draw, despite changing configurations on at least 96% of transitions through the first 32 observations. [trap.py](trap.py) reruns the first-order states with common starting configurations, seeds, burn lengths, sample counts and robust endpoint evaluation. Turning on the 5% coin can change subsequent random draws. The only protocol change between the two replay arms is the mixture probability.

| Kagome sites | Draws | R > 10⁶, staged | R > 10⁶, mixture |
|---:|---:|---:|---:|
| 48 | 4,096 | 256 | 0 |
| 108 | 4,096 | 259 | 0 |
| 192 | 2,048 | 130 | 0 |

The [replay](trap.json) is conditional on an affected seed. The independent mixture controls on 928703 have 1, 1 and 2 such draws respectively, without long residence. [nodes.py](nodes.py) flags a chain at ≥12 affected draws in each of two consecutive blocks of 16. It flagged the three staged runs and their staged replays after 32 draws. It does not alter the energy, infer bias from a single near-node draw, or stop the sampler. This is a post hoc diagnostic on these host states. It needs R from the native solver. The standard verifier sees only the full amplitude. The threshold is uncalibrated on other families.

## Reproduce

Run from transfer/ after `bash bootstrap.sh`. Use the parent study's Python and compiler versions, setting OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1. The files in this directory include frozen inputs. Check [baselines.csv](baselines.csv) against the Dec 28 research-index snapshot b8a3a423cfce124ba93c3103b8ad4971e3682bad. For an optional rebuild use `python extend/prepare.py /path/to/research/lattice-energy-factor` at the linked archive revision. The file tri.py is from that same archive. The first-order archive and new work stay on separate branches.

```sh
# In a fresh copy, use the diagnostics source at ef72fc2531b5ccc99d86b4212b02b09378b9ffe7.
export PYTHONPATH=.:"$DIAGNOSTIC"
python extend/readout.py
python extend/nodes.py
python extend/pure.py
python extend/residual.py
# Isolated upstream dependencies and the unmodified scorer's source for parity
export PYTHONPATH=.:"$UPSTREAM"
python extend/check_first.py
bash extend/parity.sh
```

For new trajectories use a different copy with a fresh empty out/ directory. Retain the supplied frozen archive inputs. Run the following with the diagnostic source on PYTHONPATH. The output names identify the experiment and seeds. On another BLAS build, recompute the Dirac inputs in a fresh copy without the four generated Dirac NPZ files if bit-for-bit comparison fails.

```sh
bash extend/pilot.sh
python extend/linear.py
bash extend/confirm.sh
python extend/dirac.py
bash extend/rematch.sh
python extend/trap.py
bash extend/direct.sh
python extend/residual.py measure
```

The second 216 test is a [post hoc independent full-ratio check](DIRECT.md). The two largest-cell follow-ups use [a pilot residual penalty](RESIDUAL.md). They are separate from the planned transfer estimates. The deterministic controls [check_first.py](check_first.py) use fresh inverses with NetKet neighbors. [parity.py](../parity.py) checks the signed polynomial against the independent JAX formula on fixed, extreme and evenly spaced holdout configurations. Original arrays live in [out](../out). The timings in the metadata are under concurrent CPU load.

# Does a second step improve the other first-order states?

[Results table](TABLE.md) · [Chain diagnostics](results.json) · [Transfer plan](../full/PLAN.md) · [Full verifier checks](../full/README.md)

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

# Which electron correlations still lower the energy?

**Both frozen corrections lowered energy relative to their own submitted
parents on all 12 independent test runs at rₛ = 40.** The strongest 2D
improvement came from extending the pair terms to shorter wavelengths.
In 3D the sign and spin dependence of one narrow band mattered. All gains
here are finite-cell research estimates in µHa per electron. A positive
gain means a lower variational energy. The JSON files use the opposite
convention, candidate minus reference.

| Frozen state | Parent | Test draws | Paired gain | Direct local-energy check |
|---|---|---:|---:|---:|
| [Square, 21 polarized](square.py) | [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) | 393,216 | 0.787 ± 0.015 | 0.849 ± 0.062 |
| [Simple cubic, 7+7](radial3.py) | [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | 1,114,112 | 0.436 ± 0.014 | 0.427 ± 0.035 |

The [combined table](evidence/joint.json) describes disjoint post-fit tests.
Each row combines runs weighted by draws. The two estimates share samples.
Uncertainty here is one standard error from the ratio influences averaged
within each independent chain. The seed-level errors for the paired gains
are 0.011 and 0.0115. The runs differ in sampled state, chain count or move
family. The initial test and its replications are reported separately below.
No pilot, exploratory transfer or reused training chain enters these rows.

The [source and checkpoint digests](../inputs.json) fix the comparison.
Both new states keep the exact parent weights and multiply the parent by
exp(tanh(F)). F is a centered linear combination of periodic observables.
A real, positive, bounded factor leaves the nodal surface and signs fixed.
It does not test a change of spin sector, a new phase, or scaling at large N.

## What worked in the square

The [earlier harmonics correction](../harmonics.py) gained 0.433 ± 0.018
on parent samples. Reversing the comparison on its own new samples gave
[0.391 ± 0.019](evidence/reverse.json). The residual still had a strong
charge response near |h| = 7, where the wavevector is 2πh/L.
The [new fit](models.json) uses independent square-symmetry orbits through
|h| = 6 and overlapping radial bands above that, with two closed triples.

* On the two harmonics runs the [frozen primary fit](evidence/nested.json)
  gained 0.392 ± 0.011 over harmonics and 0.783 ± 0.022 over #39.
  The refitted radial extension accounted for 0.346 ± 0.010. Splitting
  the two orbits at |h|² = 25 added 0.0055 ± 0.0021. The second
  distinct-electron triple, squared lengths (17,25,26) and determinant
  19, added 0.0404 ± 0.0035. These are sequential refits, so the amounts
  depend on ordering. Four more triples gave 0.0232 ± 0.0028 by gradient
  cost but −0.0014 ± 0.0138 by direct local energy. They stay out.
* [Direct sampling of square.py](evidence/direct2.json) gave
  0.791 ± 0.021 versus #39. The held-out h7 slope went from −24.0 and
  −21.2 chain errors on harmonics to −1.0 and −1.0. The new triple went
  from −9.3 and −7.3 to +0.5 and −0.7. See the raw profiles for the
  harmonics runs [390260](evidence/profile-390260.json) and
  [390261](evidence/profile-390261.json) and the square runs
  [390270](evidence/profile-390270.json) and [390271](evidence/profile-390271.json).

## What worked in the cube

The [pilot](evidence/pilot.json) showed excess scatter primarily in the
(4,6,6) charge triple (descriptive Q-test p = 0.026). On
[393,216 new parent draws](evidence/fresh.json), keeping the (4,6,6)
and (8,8,8) charge triples gained 0.0640 ± 0.0089. The incremental
charge-spin-spin triple raised the energy by 0.0121 ± 0.0025 and hurt
on every seed. The scatter is smaller in the new charge test (p = 0.33).
The old scatter has no established physical cause.

Transferring the radial basis to cubic symmetry and fitting separate
charge and spin pair terms increased the [exploratory gain](evidence/transfer.json)
to 0.394 ± 0.024. These four runs had already been examined, so we excluded
them from confirmation. The [first two unused runs](evidence/unlike.json)
gave 0.393 ± 0.031, with excess scatter (seed error 0.062, p = 0.047).
Sampling [radial3.py itself](evidence/direct3.json) gave 0.471 ± 0.043
and [four more parent runs](evidence/matched.json) gave 0.442 ± 0.018.

### A spin-selective signal near L/5

Let ρ↑ and ρ↓ be the spin-resolved density modes. The charge and spin
powers are |ρ↑ ± ρ↓|²/N. Their difference isolates the opposite-spin
cross term. Near |h| = 5 the fitted coefficients were almost equal and
opposite. Removing the tiny same-spin coefficient was a weak control.
We therefore compared **equal magnitudes**, keeping all other coefficients
fixed. The tent weight falls to zero at 4.5 and 5.5.

| Matched correction versus leaving this band empty | Paired gain | Direct check |
|---|---:|---:|
| Opposite spin, fitted sign | +0.0723 ± 0.0029 | +0.084 ± 0.021 |
| Opposite spin, reversed | −0.1909 ± 0.0029 | −0.203 ± 0.021 |
| Same spin, first sign | −0.0497 ± 0.0027 | −0.069 ± 0.019 |
| Same spin, reversed | −0.0526 ± 0.0027 | −0.034 ± 0.019 |

Each of the four new seeds favored the original opposite-spin direction.
The primary gain was 0.0760 ± 0.0035 for collective moves and
0.0687 ± 0.0046 for single-electron moves. Single-electron results had
extra scatter (p = 0.022 for two runs). Across all four, the seed error
was 0.0048. Two earlier seeds had disagreed on the size of this deletion
(0.075 versus 0.164). In the new paired test the difference between
estimated gains was 0.0117 ± 0.0211 with their covariance included.
The earlier discrepancy did not replicate.

The held-out opposite-spin slope went from +13.0 and +11.6 chain errors
on [#51, collective](evidence/profile-510270.json) and
[#51, single](evidence/profile-510271.json) to −0.7 and −0.3 on
[radial3, collective](evidence/profile-510280.json) and
[radial3, single](evidence/profile-510281.json). This indicates a missing
correlation in this wavefunction. The band is indexed by the cell length,
so a physical length scale needs tests at other particle numbers.

## What transfers to other densities?

A [comparison of the archived slopes](bands.md) identifies the same
opposite-spin direction on both cubic parents. Increasing the coefficient
near |h| = 4 and reducing it near |h| = 5 predicts lower energy in each
sampler at both densities. The square's best two bands at 40 give no
clear benefit at 30. These slopes motivate a one-parameter experiment.
All measured gains below use the full corrections or their stated subsets.

The same Fourier basis helped at both new densities **after refitting**.
Copying all coefficients gave a loss on each of the four first test runs.
The parent state also changed, especially the square ansatz. These comparisons
cannot isolate the effect of density.

| Parent and target | Copied gain on first test | Copied gain on replication | One fitted scale on replication | Refitted gain on replication | Refitted direct check |
|---|---:|---:|---:|---:|---:|
| [#38 square, rₛ = 30](evidence/density-38.json) | −0.345 ± 0.026 | −0.327 ± 0.025 | +0.176 ± 0.009 | [0.518 ± 0.016](evidence/adapt-38.json) | 0.581 ± 0.076 |
| [#50 cubic, rₛ = 60](evidence/density-50.json) | −0.127 ± 0.019 | −0.123 ± 0.015 | +0.0032 ± 0.0018 | [0.411 ± 0.023](evidence/adapt-50.json) | 0.473 ± 0.060 |

Each cell has 196,608 draws for each stage. The first tests use the original
coefficients and training centers at the new 2π/L, with the target parent
and checkpoint. The direct local-energy losses on that stage were 0.060 ± 0.149
and 0.084 ± 0.048. Those first direct checks are inconclusive. Signs,
log amplitudes and kinetic energies of the [square parent](evidence/density-38-base.json),
[copied square](evidence/density-38-full.json), [cubic parent](evidence/density-50-base.json)
and [copied cubic](evidence/density-50-full.json) matched the independent checks.
The largest discrepancy in the automatic derivative path was below
10⁻¹⁵ Ha, and below 10⁻⁷ Ha on the finite-difference path, in total energy.

We then used both first-test ensembles as training data, fitting the same
second-order model with the same regularization as at rₛ = 40. The
[plan](https://github.com/jjoshua2/open-problems/blob/a5baed1ebf10da9d2d5a247718189e0f79be74f7/research/heg-residuals-25/followup/plan-adapt.md)
and [fits](https://github.com/jjoshua2/open-problems/tree/6af2f1b123a7c9fd0bd1d004f97d47d35283b9d9/research/heg-residuals-25/followup)
precede the replication draws. Both move families favored the refits.
The seed-level errors on the refitted gains are 0.020 and 0.013.
The square [adapt30.py](adapt30.py) gained 0.423 ± 0.015 with pair terms
alone. Adding triples and refitting gained another 0.095 ± 0.006.
The cubic [adapt60.py](adapt60.py) gained 0.395 ± 0.022 with pairs
and 0.015 ± 0.004 more with triples. The latter increment is inconclusive
by the direct local-energy check (0.011 ± 0.012).
The separate derivative checks of the two refits remain unresolved after
the workspace outage. Treat both refits as provisional. The parent and
copied-state checks above completed. A separate [coefficient audit](bands.md#reproduction-and-export-checks)
matched both refits to their exported source.

In an exploratory comparison we held the old shape fixed and fitted
only one scale α multiplying U, using the same first-stage training draws
and α in [0, 1.5]. The fitted scale was [0.365 in 2D](evidence/scale-fit-38.json)
and [0.124 in 3D](evidence/scale-fit-50.json). The full refit beat that
single adjustment by [0.343 ± 0.014 in 2D](evidence/scale-38.json)
and [0.407 ± 0.023 in 3D](evidence/scale-50.json). The 3D scale alone did
not clear two errors. The relative strengths of the terms matter.

### How much could a final scale adjustment buy?

For the two original cells, [scale.py](scale.py) also checks the energy slope
and curvature along the fitted log-amplitude correction on direct candidate
samples. Local quadratic interpolation places the minimum near α = 1.046 in
[2D](evidence/scale-39.json) and 1.094 in [3D](evidence/scale-51.json).
The predicted extra gains are only 0.0015 and 0.0035 µHa/e. The 3D slope
is within two errors of zero. Increasing the scale by 15% had no convincing
benefit on any of the four cells. These estimates concern a single direction.
They give no bound on errors in the nodes, missing correlations or distance
to the exact ground state. No scale change was made to a measured state.

## Measurement limits

For a real shift U in log amplitude the new density has relative weight
w = exp(2U). Integration by parts on the periodic cell gives a weighted
mean of the sampled state's local energy plus |∇U|²/2. The independent
formula for the local-energy shift is −∇log|ψ|·∇U − (ΔU + |∇U|²)/2.
Both estimators account for the normalized weights of each state. The
[implementation](paired.py) subtracts the two influences before estimating
uncertainty and records time halves and leave-one-chain-out estimates.

Minimum weight overlap, mean(w)² / mean(w²), was 0.993 in 2D and 0.997
in 3D. It measures weight concentration alone. The largest energy R-hat
was below 1.002 and the largest log-amplitude R-hat below 1.008.
Every time half and every leave-one-chain-out estimate favored the new
states on both methods. Systematic and model-selection uncertainty remain.

Sampling used the [pinned native research code](../inputs.json) with the
[3D extension](../fast/kernels/par51.py). The [square](evidence/square-replay.json)
and [cubic](evidence/radial3-replay.json) replays checked 4,096 spread signs
and log amplitudes per state, both kinetic methods on 256 positions, plus
continuity, exchange, compression and other physics checks. All nine
replay checks passed on each pooled set. These diagnostic files have
`qualified: false`. Direct native estimates for the new states were
−24,498.813 ± 0.343 and −17,828.152 ± 0.970 µHa/e. They do not establish
new absolute energy records. Keep the entry branches and result rows unchanged.

## Full research pairs

The [two-sampler check of square.py](verification.md) passed with an
R-hat warning on each sampler. Its energy of −24,498.648 ± 0.390 µHa/e
is lower than the archived #39 pair by 0.539 ± 0.564 µHa/e. The difference
is inconclusive. The workspace went offline before the raw cards could be
archived, interrupting the radial3.py and earlier harmonics.py runs.
The [verification notes](verification.md#replaying-the-recorded-plans)
preserve all three plans and replay instructions. Only the organizers
can report official energies.

## Reproduction

Use a clean copy of the [parent experiment](../README.md#reproduce) with
its pinned inputs, compiler, CPU settings and parent samples. Run from
`research/heg-residuals-25`. Use the [2.6.1 index](https://github.com/jjoshua2/open-problems/tree/1c7da2236f075a77266c956363d97a1f92bb64ec)
for profiles and controls. Sampling, the fixed-input checks and replays at
rₛ = 40 used the 2.6 runtime. No changes to those measurements were needed
for the new diagnostic. Keep the frozen JSON files for exact replay. Commands
marked as fits regenerate them and can give last-bit differences across builds.

```bash
export JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$INDEX/verifier:$PWD/fast/kernels:$PWD"
python prepare.py --density

python followup/scan.py 390253 390254
python followup/basis2.py                             # fit
python followup/emit.py
python followup/test_basis.py
python followup/reverse.py 390260 390261 pool
python followup/confirm2.py 390260 390261 pool
python followup/direct2.py 390270 390271 pool

python followup/ablate.py train 510251 510255 510256 510257 pilot
for s in 510260 510261 510270; do python sample.py 51 "$s" 64 1536 14; done
for s in 510262 510263 510271; do python sample.py 51 "$s" 64 1536 14 --one; done
python followup/ablate.py 510260 510261 510262 510263 fresh
python followup/emit3.py
python followup/transfer3.py fit 510260 510261 510262 510263 pool  # refit
python followup/emit_radial3.py
python followup/unlike.py centers 510270 510271 pool
python followup/direct3.py 510280 510281 pool
for s in 510290 510291 510292 510293; do bash followup/matched.sh "$s"; done
python followup/matched.py pool
python followup/joint.py
python followup/crosscheck.py harmonics square cubic radial3
python followup/replay.py square
python followup/replay.py radial3
python followup/profile.py 390253 390254 390260 390261 390270 390271 510270 510271 510280 510281
python followup/parity.py 0 1
```

The [collective](evidence/control-0.json) and [single-electron controls](evidence/control-1.json)
used 65,536 draws each. Adding the all-draw probe preserved the recorded arrays
byte for byte, energy, uncertainty, warnings, qualification and physics checks.
The optional analysis has a time cost near a wall-clock cap.

The plans precede their respective confirmation results. See
[charge triples](https://github.com/jjoshua2/open-problems/blob/9a55ed3bfd5f2ba1d71b3f539e0f05d28466689d/research/heg-residuals-25/followup/plan.md),
[square fit](https://github.com/jjoshua2/open-problems/blob/3e05190793d5d8f67de9d07e9c85caf3b7615598/research/heg-residuals-25/followup/plan2.md),
[cubic extension](https://github.com/jjoshua2/open-problems/blob/93b15c5755662734a38acd9cf0ff7fbcac1e762a/research/heg-residuals-25/followup/plan-transfer.md),
[matched spin amplitudes](https://github.com/jjoshua2/open-problems/blob/2d005327adc749ea5302270201840f8fb1045845/research/heg-residuals-25/followup/plan-matched.md)
and [density transfer](https://github.com/jjoshua2/open-problems/blob/2a0f86467020b87219e4837a2a26566b8d853c86/research/heg-residuals-25/followup/plan-density.md).

```bash
python followup/density.py emit
python sample.py 38 380301 64 1536 21
python sample.py 38 380302 64 1536 21 --one
python sample.py 50 500301 64 1536 14
python sample.py 50 500302 64 1536 14 --one
python followup/density.py 380301 380302 500301 500302 pool
python followup/profile.py 380301 380302 500301 500302
python followup/density.py check-38-base check-38-full
python followup/density.py check-50-base check-50-full
```

To repeat the target-specific fits and exploratory scale checks, keep the
first-stage parent samples above. Use this independent validation sequence.

```bash
python followup/adapt.py fit-38 fit-50
python sample.py 38 380311 64 1536 21
python sample.py 38 380312 64 1536 21 --one
python sample.py 50 500311 64 1536 14
python sample.py 50 500312 64 1536 14 --one
python followup/adapt.py 380311 380312 pool-38 500311 500312 pool-50
python followup/adapt.py check-38
python followup/adapt.py check-50
python followup/scale.py 39 51 38 50
```

## CPU performance and parity

The [2.6.2 snapshot](https://github.com/jjoshua2/open-problems/commit/0b3c3461204f497d108d68b07ee429789c6c20da)
adds optional concurrent local-energy evaluation on a single CPU backend.
It still uses the isolated JAX state and the same derivative paths for
every configuration. Each timing is the median of three warm passes over
128 positions with chunk size four, on four logical CPUs. Timing is
machine-specific, especially with other jobs in flight.

| Exported state | Serial | Four workers | Wall-time ratio |
|---|---:|---:|---:|
| [square.py](evidence/cpu-square-revrev.json) | 34.90 s | 13.04 s | 2.68× |
| [radial3.py](evidence/cpu-radial3-revrev.json) | 18.69 s | 6.67 s | 2.80× |

The serial baseline here uses synchronous dispatch and the same chunks
as the threaded version. The outputs matched byte for byte. These ratios
apply only to the timed local-energy step with reverse-mode differentiation.
They exclude compilation, burn-in, proposals and final checks. Concurrent
workers need more memory. A separate test using multiple logical JAX devices
differed by 1.1 × 10⁻¹⁶ and failed the byte comparison. That approach was
discarded. A separate derivative timing sweep stopped under memory pressure
after two batch sizes on the square. No derivative change shipped.

The [collective](evidence/workers-0.json) and [single-electron](evidence/workers-1.json)
Slater controls at 65,536 draws each matched their archived hashes,
warnings, gates, energies and uncertainties. For these two controls we
also compared the default arrays with four workers plus the new diagnostics.
The current launcher and research tests passed, including the full Hubbard pair.

```bash
# In the parent directory, switch INDEX to the pinned 2.6.2 worktree.
export PYTHONPATH="$INDEX/verifier:$PWD/fast/kernels:$PWD"
taskset -c 0-3 python followup/bench_threads.py square 4 revrev
taskset -c 0-3 python followup/bench_threads.py radial3 4 revrev
taskset -c 0-3 python followup/parity.py 0 1 --workers 4
```

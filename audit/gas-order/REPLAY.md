# Reproduce the order and robust-fit checks

[Findings](README.md) · [BCC reservation](../../claims/X-bcc64-order100.md) ·
[FCC reservation](../../claims/X-fcc136-robust.md) · [Inputs and toolchain](../gas-transfer/REPLAY.md#sources)

Both jobs used the research-index snapshot at `2789f601` plus the
two claims, with research verifier `248067cfa4da20afa2d92c50c1670c1254aa2b9b`.
The solver supplies the observables. The pinned upstream
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` supplies diagnostics and
the independent Ewald implementation. No verifier card is produced.
The run used the same two native binaries as the [previous tests](../gas-refit/REPLAY.md).
GCC 14.2.0, Xeon Platinum 8573C, Python 3.12.16, NumPy 2.5.3,
SciPy 1.18.1, JAX 0.8.3 x64. Times include contention on a shared
CPU and overlap across jobs. Peak memory and exact core-hours are unknown.

## Compact replay

Use Bash. Set the research-index checkout as `INDEX` and an empty working directory.
Keep assertions enabled. Compare the measured values and thresholds if
different library versions give different rounding.

```sh
set -eu
python "$INDEX/verify.py" --pins
D="$INDEX/audit/gas-order"
R="$INDEX/audit/gas-refit"
A="$INDEX/audit/gas-transfer"
B="$INDEX/audit/bcc64"
UP=$(python "$INDEX/verify.py" --upstream --path)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
export PYTHONPATH="$D:$R:$A:$B:$UP"
python "$D/test_order.py"
mkdir bcc fcc
cp "$D/bcc/pilot.npz" bcc/
cp "$D"/fcc/*.npz "$D"/fcc/{models,numerics}.json fcc/
(cd bcc && python "$D/order.py" bcc direct pilot && python "$D/plot_order.py")
(cd fcc && python "$D/robust.py" && python "$D/report136.py")
```

The [tests](test_order.py) include a second derivation of the gains
and errors from per-chain sums, a solitary extreme gradient, energy
offset invariance, checks of the signed lift derivatives and both
sets of extreme positions. Compact analysis needs no training engine.

## Rebuild positions and checks

Use another empty working directory, the same variables, Bash and
a clone of the fork at `OP` with both training commits fetched.
Absolute paths matter. Use separate Python processes for the two
engine modules. The native binary and random paths are host-dependent.
The BCC script pins the original binary. If it differs, use the compact
replay for exact evidence and validate the new build before starting a
separate experiment. Adjust CPU affinity to available cores.

```sh
ROOT="$PWD"
mkdir rounds spin br3 fr3
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
git -C "$OP" archive fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b:qmbl-gas-rounds-spin | tar -C spin -xf -
export PYTHONPATH="$ROOT/rounds/train:$ROOT/rounds:$D:$R:$A:$B:$UP"
cd "$ROOT/br3"
cp "$R"/bcc/{train100.json,check-joint.json,joint.npz,matched.npz,motion.npz} .
OMP_NUM_THREADS=6 python "$D/trace100.py"
python "$D/order.py" bcc direct pilot
python "$D/plot_order.py"
OMP_NUM_THREADS=4 python "$D/stress_order.py" bcc --select

cd "$ROOT/fr3"
export PYTHONPATH="$ROOT/spin/train:$ROOT/spin:$D:$R:$A:$B:$UP"
OMP_NUM_THREADS=3 python "$A/probe136.py" >probe.json
# Reuse the response bank from this archive or regenerate its input
# private136.npz by following the earlier draw136.py instructions.
cp "$D/fcc/response.npz" .
# For a regenerated input only, reconstruct and verify the response.
if test -f private136.npz; then OMP_NUM_THREADS=3 python "$D/response136.py"; fi
python "$D/robust.py"
OMP_NUM_THREADS=1 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false taskset -c 0,1 python "$D/prepare136.py"
OMP_NUM_THREADS=3 python "$D/score136.py"
python "$D/report136.py"
OMP_NUM_THREADS=1 python "$D/stress_order.py" fcc --select
```

The [prior FCC sampling instructions](../gas-refit/REPLAY.md#full-experiment)
create the old positions using the previous seed. Here the local
positions were still available. [The derivative extractor](response136.py)
checks their full digest, candidate hash and every parent log magnitude
and sign. It checks the signed linear reconstruction against both states
on all 1,536 positions. The archived response suffices for refitting.
For checking only the saved extreme inputs, copy the matching
`extreme.npz` into the appropriate working directory with its trial
weights and run [stress_order.py](stress_order.py) without `--select`.

## Estimation details

**BCC.** [The trace](trace100.py) follows the [prior schedule](../bcc64/bank.py).
The 12 jittered lattice chains start near their sites. The 12 uniform
chains first receive 28 groups of 50 plain moves, adapting the width
to 45% acceptance. Both groups then receive 50 cycles of ten drift
and five plain proposals, adapting the drift time toward 60%.
The production step size stays fixed. Each of the 1,024 blocks consists
of four drift plus four plain proposals. Seed 1006411. `warm` stores
the initial order and all 78 warm-up points. `ql` stores order and
log amplitude at each block. `rows` stores candidate and parent on
every fourth block, with energy, log magnitude and the two kinetic terms.
`signs` gives their relative signs. Repeated blocks are correlated.
The warm-up estimates never enter the energies.

[Order analysis](order.py) computes the mean of the six squared
normalized Fourier magnitudes from the frozen state's reciprocal
vectors. This quantity is translation invariant. The split R-hat
and integrated autocorrelation times use the pinned implementation.
The rough finite-length prediction for order R-hat is
`sqrt(1 + (IAT - 1)/(blocks/2))`. It approximates a stationary scalar
series and is not a convergence criterion. A single regression slope
estimated on the earlier parent sample is applied unchanged to the
two candidate samples. The residual measures how much variation in
log amplitude tracks order. It never enters a weight or an energy.

The gain sensitivity uses the centered first-order influence of the
two normalized energy means. Its covariance with order, divided by the
order standard deviation, gives a descriptive effect per one standard
deviation. Delete-one-chain errors recompute the influence, covariance
and scale. Multiplying that effect by the standardized difference in
starting-group order gives a linear comparison with the observed gain gap.
It does not identify a causal effect. Time windows use fresh normalizations
on each slice. The traces, slices and overlapping prefixes are never
treated as independent replications.

**FCC.** [The solver](robust.py) scales the 12 signed derivative
columns by their standard deviations on the old 160-row training
pencil. It projects out the parent, symmetrizes the projected
Hamiltonian relative to the parent energy and clips negative curvature
eigenvalues to zero. This sample curvature is a training approximation.
Add 20 times the identity to obtain the step metric. Both arms use the
same metric and the same limits.

Reweight the 24 spent chains to the parent. Compute the gradient as
twice the weighted covariance of local energy and log derivatives.
Whiten chain contributions by the Cholesky factor of the metric.
The robust arm finds their multivariate Huber center. Its cutoff is
1.5 times the median distance to the coordinatewise median in this
space. The control uses the mean. Take the corresponding downhill
step and shrink along that ray until both training sets meet the
0.0299 RMS and 0.199 maximum ratio-change limits. Check signed overlap,
weight concentration and [cancellation](../gas-refit/README.md#fcc-136)
independently. A robust training gradient may be biased.

Fold membership is the chain index modulo four. Refit on 18 chains
and evaluate the negative linear term less the quadratic cost on
the six held-out chains using their ordinary untrimmed gradient.
The ridge sets the step and is excluded from the forecast.
Also refit after omitting each chain and measure the cosine of the
two changes in signed ratios on the common 160-row pencil.
All 24 chains then enter the final frozen fits. No new observations
enter either optimization. [Fixed probes](prepare136.py) run before
[fresh sampling](score136.py). The parent has 200 drift warm-up moves,
then ten drift and ten plain moves per observation. Seed 1363011.

**Both systems.** The [paired estimator](../gas-refit/analysis30.py)
uses squared ratios normalized over the sample, recalculated in each
delete-one-chain replicate. The signed Hermiticity estimate is diagnostic.
The [FCC report](report136.py) compares all three states on the same
positions. The [extreme checks](stress_order.py) probe maximum absolute
primary influence and the most unusual order (BCC) or highest component
cancellation (FCC) on the energy rows. They retain every observation.
No trimming, rescoring with a different estimator or rerolling.

The exact FCC decomposition in [report136.py](report136.py) uses
weights normalized to mean one. With parent energy A, trial energy B
and trial weight w, split the raw gain into the mean of A − B and the
mean of (1 − w)(B − mean(B)). This identity leaves the total unchanged.
Row and chain deletions renormalize weights. The time contrast in
[order.py](order.py) likewise computes both temporal slices inside
each chain deletion, retaining the covariance between slices.

# Reproduce the rs 100 joint fit and rs 30 bounded lift

[Decisions](README.md) · [BCC plan](../../claims/X-bcc64-joint100.md) ·
[FCC plan](../../claims/X-fcc136-bounded.md) · [Inputs and hashes](../gas-transfer/REPLAY.md)

These are solver experiments. They do not produce verifier cards.
Use separate BCC and FCC directories. The two training engines have
different Python interfaces under the same module names.

## Recompute estimates without a sampler

Use the research-index checkout as `INDEX`. Run in an empty work directory.
This experiment started at index `3853c85dfeb880b3d60b4da60ecd1548be2ec503`,
research verifier `248067cfa4da20afa2d92c50c1670c1254aa2b9b`.
The statistical diagnostics and Ewald reference come from the upstream
pin `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`. Check the pins first.

```sh
set -eu
python "$INDEX/verify.py" --pins
R="$INDEX/audit/gas-refit"
A="$INDEX/audit/gas-transfer"
B="$INDEX/audit/bcc64"
UP=$(python "$INDEX/verify.py" --upstream --path)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
export PYTHONPATH="$R:$A:$B:$UP"
python "$R/test_refit.py"
mkdir bcc fcc
cp "$R"/bcc/*.npz "$R"/bcc/train100.json bcc/
cp "$R"/fcc/*.npz "$R"/fcc/bounded.json fcc/
(cd bcc && python "$R/analysis30.py" bcc)
(cd bcc && python "$R/analysis30.py" direct)
(cd fcc && python "$R/analysis30.py" fcc)
```

[Regression tests](test_refit.py) also recompute five primary contrasts
directly from per-chain sums of energy, weight and weighted energy.
They compare those gains and delete-one-chain errors to the archived
values without using the analysis estimator.

[Analysis](analysis30.py) treats the sampled state as the density for
every measurement. For each trial, form the signed wavefunction ratio,
square and normalize it across observations. Compute each weighted
mean including the new normalization in every delete-one-chain replicate.
A positive contrast means the proposed state lowers the energy.
FCC and the second BCC experiment sample the proposed state, so their
gain is reweighted parent minus direct candidate. The first BCC test
uses direct parent minus reweighted candidate. The matched BCC comparison
subtracts two trial energies on the same rows. The signed Hermiticity
correction is a diagnostic only. Weight counts use the reciprocal of
the sum of squared normalized weights, before correcting for serial
correlation. Tail estimates and maximum row influences are reported
separately from the maximum shift under deleting an entire chain.

## Full experiment

Follow the [source setup](../gas-transfer/REPLAY.md#regenerate-the-observations)
in another empty directory with the same shell variables and `OP` pointing
to a clone of the fork with both commits fetched. Tested on a shared
Xeon Platinum 8573C, GCC 14.2, Python 3.12.16, NumPy 2.5.3, SciPy 1.18.1
and JAX 0.8.3 x64. The two strict double binaries and compile flags
match the [previous table](../gas-transfer/REPLAY.md#sources).
Wall times overlap and include contention. Total CPU time and peak RSS
are unavailable. The native builds and trajectories can differ by host.

```sh
ROOT="$PWD"
mkdir rounds spin br2 fr2
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
git -C "$OP" archive fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b:qmbl-gas-rounds-spin | tar -C spin -xf -
export PYTHONPATH="$ROOT/rounds/train:$ROOT/rounds:$R:$A:$B:$UP"
cd "$ROOT/br2"
# Restore the old training bank if not retained locally.
OMP_NUM_THREADS=1 python "$A/validate30.py" 100 parent
OMP_NUM_THREADS=6 python "$A/sample100.py"
OMP_NUM_THREADS=6 python "$R/joint.py" base100.npz
OMP_NUM_THREADS=1 python "$A/validate30.py" 100 joint matched motion
OMP_NUM_THREADS=6 python "$R/draw100.py"
OMP_NUM_THREADS=5 python "$R/replay100.py"
python "$R/analysis30.py" bcc
OMP_NUM_THREADS=1 python "$R/stress.py" bcc --select
# The independent reverse experiment is a second, fixed budget.
OMP_NUM_THREADS=6 python "$R/reverse100.py" sample
OMP_NUM_THREADS=4 python "$R/reverse100.py" evaluate
python "$R/analysis30.py" direct
OMP_NUM_THREADS=4 taskset -c 2,3,4,5 python "$R/stress.py" direct --select
cd "$ROOT/fr2"
export PYTHONPATH="$ROOT/spin/train:$ROOT/spin:$R:$A:$B:$UP"
OMP_NUM_THREADS=1 python "$A/probe136.py" >probe.json
OMP_NUM_THREADS=3 python "$R/bounded.py"
OMP_NUM_THREADS=1 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false taskset -c 0,1 python "$A/validate30.py" 30 refit
OMP_NUM_THREADS=3 python "$R/draw136.py"
python "$R/analysis30.py" fcc
OMP_NUM_THREADS=1 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false taskset -c 0,1 python "$R/stress.py" fcc --select
```

Adjust the affinity to available cores. To repeat only the saved
extreme checks, use the matching training engine and run `stress.py` in
the compact replay directory without `--select`. The archived coordinates
identify the actual rows used. The labels `check-joint.json` and
`check-refit.json` refer to fixed initial probes. The latter is the
new constrained candidate. The earlier failed state remains in
[the original archive](../gas-transfer/fcc/check-refit.json).

## What is fixed

**BCC.** [Fit](joint.py) verifies every position block hash and parent
row against the previous 12,288-observation archive. The training bank
used seed 1006401. Zero the fourth-round amplitude and motion, retain
its fixed ranges and recompute its centering vector from the first 512
training positions. Check zero extension on eight positions. The joint
and matched arms each change 165 coefficients. The latter changes
the existing third round only. The motion arm changes 120 fourth-round
coefficients. Use the same [four-fold response procedure](../bcc64/fit.py)
with chain IDs modulo four, one short drift proposal at one tenth the
original step variance (seed 1006437) and 256 squeezed training positions
(seed 1006438). Clip 33 training targets to ten median absolute deviations.
No evaluation value is clipped. Check each fitted direction by finite
differences on the first 48 training positions.

[Sampling](draw100.py) uses the original warm-up schedule on new chains.
[Replay](replay100.py) reads whole 32-step blocks. The live job used
`--watch` to overlap evaluation with sampling. Each block binds
its position and candidate hashes. `base` stores step, chain and the
five parent observables from [bank.py](../bcc64/bank.py).
`rows` stores trial, step, chain and the first four observables
(energy, log magnitude, Laplacian kinetic, gradient kinetic). `signs`
contains relative signs. `sampler.npz` retains the seed, adaptation,
acceptance, order of hashes and elapsed sampling time.

**Independent BCC reverse test.** The [second reservation](../../claims/X-bcc64-reverse100.md)
followed the completed parent-density screen. It fixes the SHA-256 of
the original joint fit. A different host rebuilding floating point arrays
can give another hash. Use the archived [joint](bcc/joint.npz),
[matched](bcc/matched.npz), [motion](bcc/motion.npz) and
[training record](bcc/train100.json) to test those exact states.
[Reverse sampling](reverse100.py) uses seed 1006405, 32 ordered and 32
uniform starts, and 320 observations per chain with the same warm-up
and thinning. The `back` files hold 64 time steps each. They contain
the sampled candidate including order, the four parent observables and
relative signs. The original run used `watch` for concurrent parent
evaluation. The comparison is reweighted parent minus direct candidate,
analyzed separately from the earlier experiment.

**FCC.** [Bounded fit](bounded.py) uses only the 160 training rows of
the original pencil. With `s` the column RMS of the lift derivatives,
write the coefficient change as `u/s`. Minimize the empirical Rayleigh
quotient in µHa/e plus `10 ||u||²` using SLSQP with analytic gradients
and constraints. Center the Hamiltonian by the parent energy before
forming the quotient. The change in signed amplitude ratio is linear
in the coefficients. Limit the fit RMS to 0.0299 and each absolute
change to 0.199, leaving slack inside the declared limits. Check overlap,
maximum weight and effective weight count separately. No ridge, radius
or direction is selected from the prior or current test bank.

For the lift bracket, the fractional contribution of term j is the
coefficient times its log derivative. The constant contributes one
minus their sum. The sum of the absolute fractional contributions
measures sensitivity to relative component errors. Reject a trial if
this reaches 1,000 on any of the eight fixed probes. This conservative
screen was chosen after diagnosing the previous failure. It cannot
certify other positions. Independently check all three original
packaged probes including the compressed pair at the previous absolute
tolerances. Only then [draw](draw136.py) from the frozen candidate.
`reverse.npz` stores candidate then parent, step, chain, and observables
(energy, log magnitude, sign and both kinetic estimates).
`condition` stores both condition numbers for every observation.

[Extreme checks](stress.py) select the largest absolute raw paired
influence plus the largest local energy deviation (BCC) or largest lift
condition number (FCC), deduplicating identical positions. They keep
every row in the estimates. No score or reweighting correction depends
on the extreme checks.

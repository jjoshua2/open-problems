# Measurement of the 113-electron floating crystal

**Own sampling only.** This is the [69-to-113 transfer](README.md) at rs 75
on `HEG2D/square_113_P_113_0_75`. It is a new candidate for the same row as
[#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182).
It uses a different wavefunction. The original entry stays unchanged.

**Submitted December 29 in [QMBL #656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656).** Validation and dispatch passed.
The [queue confirmation](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656#issuecomment-8198376530) requests no further pushes while the two independent
measurements are pending. Keep these entrant estimates separate from those results.
At 00:27 UTC on December 31 (19:27 EST on December 30) the head was still `02fff144`, validation was
green and the only comment was the queue confirmation. Neither independent
measurement had been posted.

The two-start mean is **-13,491.9266 µHa/e**. That is 67.43
below the listed −13,424.5 ± 0.5 and 47.92 below #182's
−13,444.004 ± 0.722. The nominal chain error is 0.0303 µHa/e.
**Tail warnings make that error unreliable.** Use the effect size and start
sensitivity to decide whether to spend verification time. Only QMBL's two
independent measurements can settle the leaderboard result.

| Start and full energy series | Seed | Mean (µHa/e) | Nominal SE | Energy R-hat | Kinetic gap in SE | Warnings |
|---|---:|---:|---:|---:|---:|---|
| [ordered](ordered.npz) | 7511301 | -13,491.9662 | 0.0441 | 1.0019 | 0.39 | tails, modes |
| [uniform](uniform.npz) | 7511302 | -13,491.8869 | 0.0416 | 1.0013 | 1.04 | tails, modes |

[A separate crowded-start test](CROWDING.md) classified 128 squeezed
clusters as clear on one seed. The closest low-amplitude endpoint was
0.143 log units below the warning cutoff. Retain the tail and mode warnings.

## How robust is the lead?

- Each run retained 128 chains × 512 measurements. The means differ by
  0.0793 µHa/e or 1.31 nominal combined SE.
  Using chain means treats successive measurements within one chain as
  dependent. Each run adapted a shared step during warm-up.
- Even the highest of the 256 chain means was
  -13,490.504 µHa/e. The least favorable of the 16 successive
  64-observation windows was -13,491.627. In a separate stress test
  that omits the lowest 1% of individual energies in each run, the worse of
  the two means is -13,491.509. The reported
  mean includes every observation. These checks cannot exclude unsampled modes.
- See [the full diagnostics](measurement.json) for both halves, acceptance,
  tail indices, high-amplitude groups, order and warm-up. The per-chain
  columns and 64-observation windows are energy, Laplacian minus gradient
  kinetic energy, minimum density-wave magnitude and log amplitude, in that
  order. The warm-up columns are move type (0 plain, 1 drift), step, tuned
  width or drift variance, acceptance, mean energy, minimum log amplitude,
  mean kinetic difference and mean order.
- Earlier short plain runs failed kinetic consistency. Both new runs use
  Metropolis-adjusted drift with plain moves, so their agreement does not
  establish that QMBL's ordinary cold starts will settle.

## Independent checks and cost

[Upstream logpsi-check](preflight-check.json) passed on 128 positions including
uniform and contact inputs. [A second check](retained-check.json) passed on
16 retained inputs, one every 64 observations in each run. The [six JAX
kinetic checks](preflight.json) agreed with compiled total local energy per
electron within 0.00000016 µHa/e for reverse-over-reverse and 0.0082 µHa/e
for finite differences of ψ. JAX, the sampler and the stencil used x64.

The [independent displacement stencil](stencil.json) differentiates the compiled
amplitude at ±h and ±2h along every coordinate for both h = 0.1 and 0.2 bohr.
Maximum discrepancies over the 16 retained positions were 0.002393 µHa/e
for the Laplacian kinetic estimate and 4.357e-05 for the gradient estimate.
It shares the amplitude implementation. [The separate conservative build](cross-build.json)
also replayed the last position of every chain and the 16 spot checks.
Across 272 rows all signs matched. The maximum energy difference was
8.449e-11 µHa/e. See the [3D caveat](PRECISION.md).

On this busy CPU host one 128-chain packaged JAX log call took a median
4.78 s over five warm calls with four allowed CPUs. Even at minimum burn the
ordinary schedules require 60,116 and 313,236 moves respectively. Completing
either in four hours would require less than 0.240 and 0.046 s per move,
before scoring. This timing is a shared-host feasibility check, not a GPU
prediction. The draft's automatic selector at `3f0ce291` correctly refused
the rounds crystal. No local official-style pair was claimed. The two own
runs took 53.1 minutes total with eight shared CPU threads,
excluding the independent checks.

## Reproduction

The [archived weights](params.npz) have SHA-256
`26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8`.
The [exact state](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py)
has SHA-256 `8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c`.
`python check_production.py` in this directory checks the retained 128 × 512
energy arrays, summaries and identities with NumPy only. The arrays use
chains as rows and time as columns. The raw data are never pooled with
the earlier pilot. The gate was reserved under [the claim](../../claims/X-heg-113-verification.md).

To rerun, prepare `raw.npz` as in [the rebuild](README.md), starting from a
clean copy of the original rounds code. Set `STRICT` to the extracted
`qmbl-gas-rounds` directory at `b51bd649a1879e9f7c0f49eeda44c6b1ee6d6ce4`.
Use the pinned upstream environment (verifier `83528b6f`) and the same
CPU and compiler for trajectory comparisons. The independent preflight
and retained checks below use two different configuration files.

```sh
set -eu
A="$INDEX/audit/heg113"
I="$QMBL/data/HEG2D/square_113_P_113_0_75.json"
UP=$(python "$INDEX/verify.py" --upstream --path)
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/train:$PWD:$UP"
for s in ordered uniform
do
  python "$A/production.py" raw.npz "$A/params.npz" "$s" "$s" > "$s.log"
done
python "$A/analyze.py" ordered.npz uniform.npz > measurement.json
python "$A/cross_build.py" . "$STRICT" "$I" "$A/params.npz" ordered.npz uniform.npz > cross-build.json
python "$A/stencil.py" raw.npz "$A/params.npz" retained ordered.npz uniform.npz
python "$A/packaged.py" raw.npz "$A/params.npz" preflight
unset PYTHONPATH
for set in preflight retained
do
  python "$INDEX/verify.py" --upstream logpsi-check --instance-file "$I"     --state jax:state.py:build --params "$A/params.npz" --configs "$set.npz"
done
```

Each run starts from its own random seed and initial positions. The
ordered start uses lattice jitter. The uniform start gets 2,300 adaptive
plain moves first. Both get 600 adaptive drift moves before fixing the
step and alternating four drift and four plain moves per observation.
Each run's error is the standard deviation of the chain means divided
by √128. The combined error is half the quadrature sum.

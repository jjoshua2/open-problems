# BCC 64 at rs 100 – variance over whole chains

[Plan](../../claims/X-bcc64-stein100.md) · [Log](../../log/2026-12-31-X-bcc64-stein100-Codex.md) · [Estimates](report.json) · [Original data](../gas-energy/README.md#bcc-64)

**Keep the raw direct result.** The correction lowered the variance of
individual local energies. It did not lower the uncertainty of the
difference between independent runs. No new Monte Carlo draws enter
this analysis. All energies and standard errors below are µHa per electron.

| Estimate | Parent #457 | Joint fit | Parent minus joint |
|---|---:|---:|---:|
| Original direct runs | −7696.31847 ± 0.02882 | −7696.38553 ± 0.02936 | +0.06706 ± 0.04113 |
| Cross-fitted diagnostic | −7696.32171 ± 0.02992 | −7696.39170 ± 0.02867 | +0.06999 ± 0.04144 |
| Change on identical samples | −0.00324 ± 0.00985 | −0.00617 ± 0.00953 | +0.00293 ± 0.01371 |

The error rose 0.74%. The plan required a 10% reduction. Against the
older quoted −7696.383 ± 0.063, the adjusted joint gain would be just
+0.00870 ± 0.06921. Neither comparison establishes a new record.

## Where the variance went

Each row below gives the variance of corrected block means divided by
the variance of raw block means. Every block stays inside one chain.
The final row holds the fitted coefficients fixed. The decision above
also accounts for refitting when a chain is removed.

| Measurements per block | Parent | Joint |
|---:|---:|---:|
| 1 | 0.914 | 0.922 |
| 4 | 0.956 | 0.956 |
| 16 | 0.989 | 0.978 |
| 64 | 0.989 | 0.995 |
| 256 | 1.015 | 0.981 |
| 2048 | 1.072 | 0.947 |

Most of the benefit disappears by 16 measurements. The regression
minimizes single-draw variance. A follow-up would fit on a separate
pilot of **block means**, freeze its length and coefficients, then
compare errors and total cost on untouched chains. The present result
does not justify another full run of this same correction.

## Controls and error accounting

In coordinates scaled by rs, let g be the gradient of log absolute
amplitude. For a periodic vector field F, the expectation of
div F + 2 F · g vanishes under squared amplitude by integration of
a divergence over a periodic cell. The fields are smooth at their
range boundary. At nodes the squared amplitude vanishes. This identity
assumes sampling the target density. It cannot repair stalled chains.

- For each unordered pair with nearest displacement d, add d f to one
  particle and its negative to the other. With t = |d|² / rc² use
  f = (1 − t)² cos(m π t) below 1 and zero elsewhere, m from 0 to 11.
  The pair divergence is 6 f + 4 t f′.
- For each of the first ten reciprocal shells, sum
  k sin(k · (xᵢ − xⱼ)) over partners and the shell's wavevectors.
  The divergence per wave is |k|² (|ρₖ|² − N). The subtraction removes
  the self term.
- The final control is the Laplacian kinetic estimate minus the gradient
  kinetic estimate. Both are already stored for every draw.

The two states use separate fits. Four folds follow chain index modulo
four, each with eight lattice and eight uniform starts. Fit ridge 0.001
on standardized training predictors in 48 chains. Subtract the predicted
correlated component using the **uncentered** held-out controls, with no
intercept subtraction. Every chain is held out once. Because the same
banks supplied earlier results and chains share a warm-up adaptation,
treat cross-fitting here as exploratory.

Refit all folds for each whole-chain deletion, preserving original fold
IDs. Use the larger of the refitted jackknife and the original upstream
chain-major blocking error. Combine independent arms in quadrature.
Report paired errors for the change. The block table and split checks
are descriptive. No clipping, thinning, reweighting or sample selection.
The original tail warnings remain. See all eight block sizes, fitted
coefficients, initial-condition splits and time splits in the report.

## Replay

The archived moments contain per-chain first and second moments and
the applied correction for every draw. They suffice to refit all
deletions and reproduce blocking. The analyzer verifies the original
measurement hashes, raw estimates, per-chain correction means and
second moments. Use Python 3.12, NumPy 2.5.3 and SciPy 1.18.1.
Set `INDEX` to this checkout and `UP` to the QMBL verifier at
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`.

```sh
S="$INDEX/audit/gas-stein"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
export PYTHONPATH="$INDEX/audit/gas-energy:$INDEX/audit/gas-replica:$INDEX/audit/gas-warm:$INDEX/audit/gas-order:$INDEX/audit/gas-refit:$INDEX/audit/gas-transfer:$INDEX/audit/bcc64:$UP"
(cd "$S" && sha256sum -c SHA256SUMS && python test_stein.py && python analyze.py)
```

To rebuild the controls from coordinates use a fresh directory and
[the original BCC environment and position archives](../gas-energy/REPLAY.md).
Use the `qmbl-gas-rounds` directory at
`b306f836d7622e4bc3d12b12e902d76e3b115b98` as `src`. The position
archives are temporary. The replay above does not require them.

```sh
export PYTHONPATH="$src/train:$src:$PYTHONPATH"
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true XLA_FLAGS=--xla_cpu_multi_thread_eigen=false
mkdir -p banks
cp -r "$INDEX"/audit/gas-energy/bcc/measurements-* banks/
# Unpack positions-bcc-1006441 and positions-bcc-1006442 in banks under their names.
cp "$INDEX"/audit/gas-refit/bcc/{train100.json,check-joint.json,joint.npz,matched.npz,motion.npz} .
OMP_NUM_THREADS=1 python "$INDEX/audit/gas-replica/native.py" bcc
g++ -std=c++17 -O3 -fno-math-errno -fPIC -fopenmp -shared "$S/fields.cpp" -o fields.so
python "$S/measure.py"
python "$S/analyze.py" --record
```

The [local binary checks](native.json) used packaged JAX 0.8.3 before
scoring. [Parent](1006441.json) and [joint](1006442.json) receipts include
timings, finite differences on seven particles, translation and BCC
period tests, and replay errors. All 262,144 gradient kinetic values
agreed within 9.4 × 10⁻¹¹ µHa/e. The largest absolute error in the
finite-difference field test was 1.08 × 10⁻⁷. Field construction took
52 s and recomputing gradients took 824 s on a shared host. The costs in
the report compare elapsed stages across different machines. They are
not a same-host speed benchmark.

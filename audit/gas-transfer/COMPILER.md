# A fixed check for FCC rounds binaries

**The signs and gradients matched in all 14 builds. Four builds still gave
the wrong sampling ratios and local energies.** Run this check in a clean
process on each machine before relying on the spin rounds trainer.
It takes eight log evaluations and three drift and energy evaluations.
It does not run a chain or require a JAX Hessian.

```sh
# SPIN points to qmbl-gas-rounds-spin with its archived states.
A="$INDEX/audit/gas-transfer"
export PYTHONPATH="$SPIN/train:$SPIN:$A"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$A/probe136.py" > probe136.json
```

Check the exit code and the JSON. The [probe](probe136.py) loads
the local double engine using its own loader and records the actual binary,
engine and state hashes. The [fixture](fcc/known136.npz) binds the same
#465 weights and positions on each host. Eight positions test the log
amplitude. On the first three, the reference also matches [packaged
x64 derivatives and upstream Ewald](fcc/check-parent.json). Every sign
must match. The probe checks maximum absolute log and gradient errors
and the range of the log difference to 1e−6. The energy and both kinetic
estimates must agree within 1e−4 µHa/e.

- **Fail.** Quarantine that binary for this comparison. Use a clean
  [#65](https://github.com/jjoshua2/open-problems/pull/65) build. A varying log
  error can change acceptance. Regenerate chains and affected fits. For a
  kinetic-only failure with valid sampling, rescore saved positions.
- **Pass.** Save the JSON with compiler, host and flags. Still check
  the exact target state against packaged JAX x64. A new host cannot
  certify a historical machine. A pass on the fixed checkpoint covers only
  the input, model, precision and three execution paths tested.

Here the [merged strict build](fcc/strict-check.json) passed and the
[old build](fcc/old-check.json) correctly exited 1. The old double path
matched every sign, with maximum gradient error 2.59 × 10⁻¹⁴ or less.
Its log error varied by 51.02 across positions. Its worst local energy
error was 7,199.55 µHa/e. These are **single-configuration errors**, not
an estimate of the bias in a measured mean.

## Which compiler options matter here?

On a Xeon Platinum 8573C with GCC 14.2, we held the C++ source, weights,
precision, positions and wrapper fixed. Each rebuild ran in a separate
process. The [full results](fcc/compiler.json) include all flags, binary
hashes and signed log differences. Rows below change one setting from
`-O3 -ffast-math -march=native` unless marked otherwise.

| Setting | Range of log error | Worst local energy error, µHa/e |
|---|---:|---:|
| Original options | 51.018 | 7199.55 |
| Disable strict aliasing | 24.744 | 7201.72 |
| Disable GNU unique symbols | 51.018 | 7199.55 |
| Disable SLP vectorization | 51.018 | 7208.77 |
| Disable loop vectorization | 3.2 × 10⁻¹² | 5.1 × 10⁻¹¹ |
| Disable unsafe math optimizations | 4.0 × 10⁻¹³ | 7.3 × 10⁻¹¹ |
| Remove fast math | 4.0 × 10⁻¹³ | 7.3 × 10⁻¹¹ |
| Use O2 | 3.2 × 10⁻¹² | 8.8 × 10⁻¹¹ |
| Target x86-64-v3 | 2.4 × 10⁻¹² | 2.2 × 10⁻¹⁰ |

The failure depends on the combination of options here. These comparisons
narrow the investigation to optimized vectorized loops with unsafe math.
They cannot identify a particular instruction, prove a compiler defect
or establish which historical jobs used a bad binary. Keep the strict
defaults. [Claude's GCC 13.3 checks](https://github.com/jjoshua2/open-problems/commit/bd37a6ae)
used other positions on another machine. Those results are compatible with
a build-dependent failure. Use the fixed fixture for the next comparison.

To replay, use the [FCC setup](REPLAY.md) on a fresh checkout, with the
`spin` tree from `fd7178a1`. Its engine.cpp is byte-identical to
`c964ac0d`. After generating `check-parent.json` in the FCC working directory,
run `OMP_NUM_THREADS=1 python "$A/compiler.py"` there. The driver builds
14 local libraries and writes `compiler.json`. Keep build products out of
the index. The archived positions come from seed 106401 with 24 plain
steps on the first input and a compressed pair on the third.
The [experiment log](../../log/2026-12-30-X-fcc136-compiler-Codex.md)
records scope and cost.

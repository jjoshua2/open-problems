# Replay the two tests

The [BCC](../../claims/X-bcc64-fourth-transfer.md) and
[FCC](../../claims/X-fcc136-lift-recheck.md) reservations froze different
experiments. Use different directories and Python paths. No program here
creates a submission, verifier score or second sampler.

## Sources

Use the [BCC merge](https://github.com/jjoshua2/open-problems/pull/64)
and [FCC merge](https://github.com/jjoshua2/open-problems/pull/65).
The source blobs and states below match these commits. Both training
branches can continue to change.

| SHA-256 | BCC 64, rs 100 | FCC 136, rs 30 |
|---|---|---|
| params.npz | `49f5be3716f8c7b552a0907a7cf079dc174262774ff622019a40e1e0229278f2` | `6f1ba2721ba9b33ed841568d544aaa950d3eecb64aace632cc487d7e8aad7877` |
| state.py | `8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c` | `0f6d376348995a517c5ba6f1b7a2cc9581c47618cfd4af36a1dd6cbb876f8081` |
| train/engine.cpp | `57404927ac5b1069b03dfb137055e7acaf0c970402225fb654f106019b396d9f` | `4195807482e18c7e233cbfcdb8e38ba9b37979ff1556c74f3c2e5c2a10731cb1` |
| train/engine.py | `5787848dc46e50090de40c51a724da55f145c8cf91f956267a47faf88457f227` | `8dfa32254c6e6216550969dc3a2cfd7b49a13df6bdae869bfb2ecd082b9f69b8` |
| Local libgas3d-strict.so | `1b294ce234eda34cae2d396df05f35015cc9b5c16b8ba23040e35295fd2abc8f` | `f31ecc38f67cd07c543ad88605c913b0c65dafb15e0e5883f86c11057d17aaf5` |

The submitted parent heads were [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
at `b77a1862` and [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
at `5da79861`. [State construction](states30.py) also checks the rs 80
[parent](../bcc64/REPLAY.md) and [fourth round](../bcc64/fourth.npz) hashes.
It reproduces every fitted array at rs 80 before using the same extension at rs 100.

Intel Xeon Platinum 8573C, shared CPU, GCC 14.2.0, Python 3.12.16,
NumPy 2.5.3, SciPy 1.18.1 and JAX 0.8.3 x64. Both builds used
`-O2 -march=native -fno-math-errno -fno-strict-aliasing -fopenmp -shared -fPIC -fno-gnu-unique -DDIM=3 -DREAL=double`.
Use a clean directory. The native binary and trajectory can change across hosts.
The bundled research verifier moved from `c33ce403` to `248067cf` during
these tests. Only upstream `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`
provided the statistical diagnostics and independent Ewald calculation.

## Recompute the comparisons without the training engines

Set `INDEX` to this branch and run from an empty directory. Point `UP` at
the stated upstream checkout if the launcher has since changed its pin.

```sh
set -eu
A="$INDEX/audit/gas-transfer"
B="$INDEX/audit/bcc64"
UP=$(python "$INDEX/verify.py" --upstream --path)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
export PYTHONPATH="$A:$B:$UP"
mkdir bcc fcc
cp "$A"/bcc/*.npz bcc/
cp "$A"/fcc/*.npz fcc/
(cd bcc && python "$A/summary30.py" 80 && python "$A/summary30.py" 100)
(cd fcc && python "$A/fcc_report.py")
```

Each BCC block has 32 steps. `rows` has axes step, state (parent, both,
amplitude, motion), chain and observable (local energy, log amplitude,
Laplacian kinetic, gradient kinetic). All energies are µHa/e.
`phase` gives the relative sign of the motion and combined trials.
`positions` binds the block to the uncompressed positions. `indices` and
`errors` identify direct checks. Time bins cover parent log and combined
evaluation, motion, amplitude gradient and reconstruction, then spot checks.
At rs 80 the combined row was already in the previous archive. At rs 100
`order100.npz` contains the six-wave order and sampling metadata. Recomputed
summaries use all observations, deleting a whole chain and recomputing
all normalizations jointly for each jackknife replicate.

## Regenerate the observations

Set `OP` to a clone of the fork with these two commits fetched. Use a
different empty directory from the analysis replay, retaining the shell
variables above.

```sh
ROOT="$PWD"
mkdir rounds spin run100 run136
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
git -C "$OP" archive fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b:qmbl-gas-rounds-spin | tar -C spin -xf -
export PYTHONPATH="$ROOT/rounds/train:$ROOT/rounds:$A:$B:$UP"
cd "$ROOT/run100"
python "$A/test_transfer.py"
python "$B/test_paired.py"
OMP_NUM_THREADS=1 python "$A/validate30.py" 100 parent
OMP_NUM_THREADS=6 python "$A/sample100.py"
OMP_NUM_THREADS=1 python "$A/validate30.py" 100 full amplitude move
OMP_NUM_THREADS=5 python "$A/factor.py" 100 base100.npz
python "$A/summary30.py" 100 --archive
mkdir jax80
(cd jax80 && OMP_NUM_THREADS=1 python "$A/validate30.py" 80 amplitude move)
OMP_NUM_THREADS=7 python "$B/bank.py" fit 8064201 64 192
OMP_NUM_THREADS=6 python "$A/factor.py" 80 fit.npz
python "$A/summary30.py" 80
cd "$ROOT/run136"
export PYTHONPATH="$ROOT/spin/train:$ROOT/spin:$A:$B:$UP"
OMP_NUM_THREADS=3 python "$A/cost136.py"
OMP_NUM_THREADS=1 python "$A/validate30.py" 30 parent
OMP_NUM_THREADS=4 timeout 7190 python -u "$A/fccfit.py"
# Expected to exit nonzero for this refit. Keep the JSON on failure.
OMP_NUM_THREADS=1 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false taskset -c 0,1 python "$A/validate30.py" 30 refit
```

The original rs 80 run used the stored fit bank. The position hash and
both state series must match [the earlier experiment](../bcc64/README.md)
exactly. If a rebuild differs, use the compact replay. Never combine
positions from one run with local energies from another. The rs 100 job
read complete 32-step checkpoints with `--watch` while the sampler ran.
The serial commands above avoid any wait for an incomplete bank.

[Reference probes](validate30.py) compare signs, log amplitudes in all
three paths, every gradient coordinate, both kinetic estimators, potential
and total energy. The rows are a jittered lattice (FCC uses 24 plain
steps), a uniform start and a compressed pair. Absolute tolerances are
1e−6 for log and gradient, 1e−4 µHa/e for each energy and exact signs.
For the FCC refit the reference streams the exact diagonal with one
forward-over-forward directional derivative at a time after two larger
trace implementations were killed. Adjust the affinity to two available
cores if needed. The [failed comparison](fcc/check-refit.json) is part of
the evidence. These probes cannot establish equilibration.

[FCC sampling](fccfit.py) saves the parent in `test.npz` before the
[control gate](fcc_report.py). Axes are step, chain and observable
(energy, log amplitude, sign, Laplacian kinetic, gradient kinetic).
The trial can proceed only on agreement within three combined errors,
passing kinetic consistency and no failing statistical gate. See the
[fixed design](../../claims/X-fcc136-lift-recheck.md) for both seeds.
The fit uses signed amplitude derivatives to build the basis. For a change
of one coefficient by d, the signed ratio r must agree with 1 + d times
the log derivative. The corresponding column of H is (r E′ − E) / d,
with energies in Ha per cell. The first column removes the old coefficients
so the constant and the 12 coefficients can be varied together. The
symmetrized, centered generalized eigenproblem uses a single diagonal
ridge of 0.001 after scaling. The direct checks include both extreme
absolute ratios. The test bank never chooses the ridge or direction.

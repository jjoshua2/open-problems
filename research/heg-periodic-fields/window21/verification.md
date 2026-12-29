# Square 21P at 30, frozen four-shell liquid

[Replay](replay.md) · [state](data/star.npz) · [signed reference](data/starref.npz) · [plan](data/upstreamstar/plan.json) · [entry](data/upstreamstar/entry.json) · [audit and hashes](data/upstreamstar/audit.json) · [combination](data/upstreamstar/summary.json)

## Two full measurements on unmodified upstream

The frozen four-shell state gave **−32062.691 ± .140 µHa/e** locally. This is an inverse-variance mean. Both runs used [upstream 83528b6f](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be), 1.14.3 with JAX 0.8.3 on CPU, no worker or residual option. The launcher came from the index with research pin 0cc96966 (2.9.1). No checkout was refreshed under this pair. The checkpoint SHA-256 is `d2c85b4d4c0d672e631fdacb5a6729e2397dafe4d1b7d86ed141d14c913eba92`. The isolated amplitude check on 19 points gave exact phases and maximum log difference 1.05e−9. Neither run flags its standard error as unreliable. This is our own verification, pending any QMBL measurement.

Each sampler used 128 chains × 512 retained configurations with 21 moves per retained configuration. Both used Gaussian Metropolis and the scorer's Ewald potential. The time split column gives the difference between halves in standard errors. The reported SE in each run is the largest of chain-mean, blocking and autocorrelation errors, here the chain-mean estimate. Variances are per-electron local energy in (µHa/e)². Kinetic comparisons are in standard errors.

| Card | Moves, kinetic | Seed | Burn moves | Energy ± SE | Variance | ESS bulk / tail | IAT | Time split | Kinetic | Hill | R-hat | Wall s |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [First](data/upstreamstar/first.json) | all, reverse Hessian | 9122941 | 2,000 | −32062.506 ± .195 | 1412.6 | 42224 / 44915 | 1.41 | −1.21 | .519 | 2.86 | 1.0087 | 6729.5 |
| [Second](data/upstreamstar/second.json) | one, finite differences of ψ | 9122942 | 42,000 | −32062.888 ± .201 | 1436.5 | 33053 / 38769 | 1.74 | −.44 | .289 | 2.68 | 1.0115 | 3366.0 |

The full pair took 10,348 s wall including setup and checks, 5.01 CPU core hours and 1.88 GB peak process-tree RSS. Bulk ESS/s was 6.27 and 9.82 respectively for the two scorer runs. Both carry tail warnings and the second also has an R-hat warning. They differ by 1.36 combined standard errors. No truncation, skipped checks or nonfinite fields were reported. The signed-amplitude check and direct samples are distinct from any native training comparison.

## Build and start sensitivity

The [build audit](precision21.py) checks both native double builds against the original JAX x64 state. The fixed probe has 12 each of uniform, squeezed, perturbed grid and three-cluster inputs plus 16 samples from stardraw2. Derivatives use coordinates in bohr. Native gradients of the log amplitude are per bohr. The stored kinetic comparison uses −500000 times the sum of the log Hessian trace and squared log-gradient norm divided by 21. All six states agree in sign, relative log amplitude (1e−7) and drift (1e−6). The maximum direct-point kinetic discrepancy is below 3e−9 µHa/e throughout. The table includes extreme artificial inputs. Three states failed the .01 µHa/e diagnostic there.

| State | Original build, worst absolute kinetic difference | Conservative recompile | Pass both |
|---|---:|---:|---|
| [rounds](data/roundsbuild.json) | .00189 | .00187 | yes |
| [refit](data/refitbuild.json) | .000176 | .000198 | yes |
| [star](data/starbuild.json) | .15624 | .07838 | no |
| [restrained](data/restrainedbuild.json) | .00393 | .00047 | yes |
| [regular](data/regularbuild.json) | .03381 | .03378 | no |
| [regular2](data/regular2build.json) | 4.62324 | 2.03750 | no |

For star the discrepancy occurs at row 15 with clustered coordinates, log amplitude −310.165 and local kinetic about −242452 µHa/e. See the separate [pilot derivative analysis](pole.md) for the near-singular problem. Neither native binary is used by either upstream measurement.

An [independent stress run](crowd21.py) starts 24 walkers per input type without filtering or clipping. Each sweep attempts an all-electron Gaussian move with width .1 and three single-electron moves with width .5 in scaled units. After 2,048 warm-up sweeps it retains 1,024 sweeps per chain. The uniform, squeezed, grid and cluster medians of log amplitude for [star](data/starcrowd.json) were initially −13.84, −370.52, 32.10 and −221.03. By sweep 256 all 96 values were between 31.21 and 39.18. The [rounds control](data/roundscrowd.json) had range 32.67 to 41.39 then. Acceptances were about .36 and .42. Energy IATs were 5.97 and 6.48. All start-stratum flags were clear. This finds no persistent crowding trap on these starts. It cannot rule out rare isolated modes. These trajectories are excluded from energy ranking.

The first star stress run stopped at metadata serialization because the peak RSS field was supplied twice. Repeating its seed after fixing serialization gave byte-identical position and measurement arrays. The two completed stress runs together took 276 s wall, .284 CPU core hours and about 300 MiB peak RSS.

## Repeat the build and crowd checks

Start in the research root with a fresh scratch area after resolving the training source and generating stardraw2 as in [replay](replay.md). Use the frozen index snapshot with c33ce403 from the launcher and the pinned CPU Python. The second command runs in the native environment.

```bash
bash window21/precision.sh rounds refit star restrained regular regular2
(
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/crowd21.py star rounds
)
```

### Why the clustered kinetic check is difficult

The [rank-one continuation](pole.md) was also run on all 64 probes per state. It reuses the original upstream feature map. The determinant contraction and the differentiation strategy are different. The table gives errors in µHa/e. Each row is chosen by the largest packaged versus shifted difference, over the 64 rows and both shifts. The condition numbers refer to the original matrix and to the ratio of largest to second-smallest singular values.

| State | Row | Condition | Second ratio | Packaged minus shifted, first and second shift | Max discrepancy on 16 direct inputs |
|---|---:|---:|---:|---|---:|
| [star](data/starbuildpole.json) | 15 | 153390 | 159 | −.055520797, −.055520752 | 4.51e−11 |
| [regular](data/regularbuildpole.json) | 40 | 4702 | 798 | .0342730, .0340890 | 7.87e−11 |
| [regular2](data/regular2buildpole.json) | 40 | 189181 | 608 | 1.753757, 1.753758 | 4.28e−11 |

On star row 15 the original native error relative to the shifted contraction is about +.1007. Native and packaged evaluations both appear sensitive. The largest disagreement between shifts elsewhere in the 64 points was .00153 for star, .00831 for regular and .00742 for regular2. The two shifts share the same feature rounding. They are no substitute for an arbitrary-precision reference. This check neither validates every clustered input nor supplies a number to subtract from a measured energy.

Repeat after the build probe using the pinned CPU environment and four-core mask above.

```bash
export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
for k in star regular regular2; do
  python3 -B window21/guard.py "work/window21/${k}buildpole.resources" "$VPY" -B -u window21/pole21.py work/window21/rounds/state.py "$k" build
done
```

# Pooling the closed density triangles

Research only. See [star.md](star.md) for the observables, free-shell calculation and directional controls. From the research root use

```bash
source motion/env.sh
nice -n 18 python3 motion/star.py --selftest
nice -n 18 python3 motion/starpool.py --generate --n 128 --rs 31 X{0..5}
nice -n 18 python3 motion/starpool.py --n 128 --rs 31 X0 X1 X2
nice -n 18 python3 motion/starpool.py --n 128 --rs 31 X3 X4 X5
# After both corresponding Refit stages have finished
nice -n 18 python3 motion/starpool.py --generate --n 128 --rs 31 R0 R1
```

The inputs are complete `motion/data/mx*.json` jobs with day metadata, the fitted model and the full-length `star_KEY.json` files. Each crystal also needs `star_shift_KEY.json` and `star_pair_KEY.json`. With `--generate`, missing files are built from `work/day/KEY.npz` and the bounded `work/grid/shiftKEY.npz`. Ordinary and bounded marginal JSONs alone do not contain their covariance. Creating the paired file needs one pass over the crystal coordinates, also used for any missing marginals. Existing marginals are checked against that pass. The three crystal files share the same measurement cost. Subsequent pooling can use the compact inputs alone. Draw-count-prefixed diagnostics are excluded.

Each pool requires a single fitted model per phase, matching full-length metadata and unique seeds across stages, phases, twists and shift streams. When [readout.py](readout.py) statistics are present, their coordinate-chain IDs must be distinct and their ordinary Bragg power and error must agree with the triangle readout. `missingChainIDs` lists jobs lacking this additional check. Existing caches assume unchanged banks for each seed and model.

## Reading a pool

The filename contains the size, density and stages in request order, for example `motion/data/starpool128r31X0X1X2X3X4X5.json`. Under `equal` and each member of `twists`, the ordinary fluid, crystal and fluid minus crystal results are `G`, `C` and `gap`. The bounded crystal and corresponding gap are `boundedC` and `boundedGap`. `free` contains exact finite-cell power and distinct-triplet expectations. The amplitude denominator in closure has no corresponding simple contraction, so no free closure is reported.

The primary measure is `estimate["starMinusTilted.triplet"]`, given as [value, chain SE]. For every job it is formed on shared frames. The chain jackknife covariance `covStarTiltTriplet` is (variance of star + variance of tilted − variance of their difference)/2. The same identity gives `covOrdinaryBoundedC` from the paired shift differences. `shiftC` is bounded minus ordinary crystal. Its negative is the change in the gap because the gas cancels. The two projections count once towards total draws.

The estimator averages whole-job statistics with equal weights over stages and twists. For closure this averages the independently estimated normalized cosines. Every covariance-sensitive contrast is recomputed on the same chain and block deletions before pooling. Errors from independent jobs combine in quadrature with their coefficients. `maxBlockSE` combines each job's own maximum block error this way, which bounds the result at any common saved width from above. It cannot exclude correlations beyond the longest checked block. No variances are estimated by treating Fourier triangles as independent draws.

`sensitivity` lists independent equal-twist point estimates in stage order, their sample standard deviation divided by the square root of the number of stages, and the range of estimates leaving one stage out. This is a check on the within-job errors. Two stages give only one degree of freedom. Never combine uncertainties from overlapping stage selections as if they were independent. Check `warnings` and the original start and time splits in the job files. Apparent preferred axes can reflect shell occupation, cell shape or the trial state.

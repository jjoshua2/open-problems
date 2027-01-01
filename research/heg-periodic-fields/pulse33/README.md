# Stronger guide at 128 and $r_s=33$

[Plan](plan.md) · [All sampler contrasts](pulse.json) · [Full signed stencils](stencils.json) · [Previous Shape](../shape33/README.md)

**The large twist 11 kinetic drift did not recur.** With a stronger guide and shorter trajectories, the crystal at twist 11 gave $B=T_{\rm Laplacian}-T_{\rm gradient}=+1.25\pm3.59$ µHa/e. Early minus late was −.43 ± 4.70, 512-block error 6.31. Prior Shape had −4.59 ± 7.06 for this time contrast. Averaging both guides gives −2.51 ± 4.24. This limits the persistent effect at the original scale. It cannot identify the cause of the isolated old warning.

The paired price contrast remains worth checking. The C11 gain from the extra triangles was larger early by .04493 ± .02461, block .02472. Earlier .05620 ± .01368, block .02421. Combined .05056 ± .01408, block .01730. This misses the three-block-error threshold. G10 gave +.06664 ± .01668, block .02387 in this fresh run. C10 changed sign to −.06528 ± .02554. No gain was selected here. Report the full trajectories.

## Raw direct means

Energies in µHa/e. Jackknife errors delete complete independent chains within the signed ratios. The block error column is the largest gap error at widths 8 through 2048 cycles.

| Draws | Twist | G | C | G minus C | Block |
|---|---:|---:|---:|---:|---:|
| Strong guide | 10 | −29221.074 ± .116 | −29221.342 ± .174 | +.268 ± .209 | .270 |
| Strong guide | 11 | −29220.793 ± .234 | −29221.454 ± .248 | +.662 ± .341 | .241 |
| Strong guide | Both | −29220.933 ± .131 | −29221.398 ± .151 | +.465 ± .200 | .180 |
| Combined | 10 | −29221.344 ± .092 | −29221.429 ± .128 | +.086 ± .158 | .177 |
| Combined | 11 | −29220.760 ± .157 | −29221.545 ± .162 | +.785 ± .226 | .178 |
| Combined | Both | −29221.052 ± .091 | −29221.487 ± .103 | +.435 ± .138 | .125 |

Each unchanged-state comparison passed the registered sampler consistency check. Combined means weight the stronger-guide job by one half and each prior batch by one quarter, normalizing each bank separately. The combined gap is +.471 ± .215 for uniform starts and +.399 ± .152 for ordered starts. Early minus late +.297 ± .274. Single-chain omissions range from +.401 to +.484. First-star power is .01206 ± .00002 G versus .07634 ± .00008 C. **The combined equal-twist gap clears three errors. Each sampler alone falls short.** This is a conditional finite-cell trial comparison. Twist 10 is unresolved. No melting radius, phase or leaderboard claim follows.

The new trajectories independently give paired Shape gains over Response of .1404 ± .0141 G and .1442 ± .0185 C raw, and .1218 ± .0086 G and .1344 ± .0056 C by price. Combining both guides gives .1519 ± .0125 and .1551 ± .0140 raw, .1294 ± .0058 and .1420 ± .0053 by price. Do not use these SEs on the absolute energies.

## What changed

Use the **bare** parent log gradient with squared norm $q$. The positive guide $D=1+q/N$ replaces $1+q/(3N)$ in MH density and guide removal. At G divide the signed measurement by $D$. At C each unnormalized positive mixture mass $b_i$ for the three possible translation anchors enters the denominator as $b_iD_i$. Equivalently divide the old unguided signed weight by $\sum b_iD_i/\sum b_i$. The physical signed numerator and projection do not change. At each kick the force depends only on position. Keep the original $3N$ taper because it affects proposals only.

[prepare_strong.py](prepare_strong.py) verifies the original source hashes and changes ten denominator occurrences in isolated modules. [strong.py](strong.py) verifies that these are the modules loaded. Independent last-row weights matched to $9\times10^{-17}$, [conditional anchor checks](fresh/C11.json) to $4\times10^{-14}$. All 12 maximum-influence points passed signed derivative checks at three widths. The strong guide's G and C balance means are −1.68 ± 2.07 and −1.73 ± 2.37. Changing both the trajectory and guide prevents attribution to a single sampler parameter.

Each cell used 8 chains, 8192 warmup and 16384 retained cycles of 5 HMC steps plus plain proposals. Total 524288 new observations. G weight ESS fraction .982, sign 1, maximum relative 1.55. C .636–.638, mean sign .991–.993, maximum 59.62. Influence variance 1193–1221 G, 1307–1327 C. Autocorrelation factors 3.43–3.59 and 2.75–2.76. Effective observations per sampling and evaluation second 21.1–21.9, excluding build, controls and postprocessing. Full run 2 h 22 at nice 19 on CPUs 16,18,20,26, about 7.85 CPU hours, 688160 KiB peak RSS. Derivative follow-up about 120 s. No GPU.

## Replay

Compact replay from the HEG research root with NumPy. Use a fresh directory without any coordinate banks.

 ```bash
export HEG_CORES=16,18,20,26 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OMP_WAIT_POLICY=PASSIVE JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES=''
nice -n19 taskset -c "$HEG_CORES" bash pulse33/check.sh
```

Full reproduction requires native dependencies as in [the earlier run](../shape33/replay.md). Reserve new work and load the latest instructions on the private INDEX checkout. Use a clean export. Check for updates at the two-hour checkpoint. No earlier trajectory is needed for the sampling.

```bash
root=$(mktemp -d)
rev=a09dea0acf69fbffb19b88c332790b1a66eb4e20
mkdir "$root/strong"
git -C ../.. archive "$rev:research/heg-periodic-fields" | tar -xf - -C "$root/strong"
echo "$rev" > "$root/strong/source.commit"
(cd "$root/strong" && ulimit -v 4000000 &&
  nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash pulse33/launch.sh) > "$root/strong.log" 2>&1
```

For import and derivative replay use an analysis copy of this branch with fresh/, pulse.json and stencils.json omitted from pulse33. The regenerated native binaries must match the original hashes. Set root to the same path as above.

```bash
source flex24/env.sh
export PYTHONPATH=work/pulse33/src:pulse33:shape33:response33:matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
bash response33/run.sh build
run_heg pulse33/prepare_strong.py
run_heg pulse33/verify_pulse.py --base "$root"
run_heg pulse33/tail_pulse.py "$root"
```

The limitations leave a practical test for subsequent work. Reverse the propagation changes one at a time on fresh C11 seeds. Analyze quarter contrasts and paired costs before changing the optimization.

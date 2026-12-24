# CPU handoff for Grok or Muse

Use a fresh checkout of the research branch codex/heg-q06. Start at research/heg-periodic-fields. This code has no leaderboard interface. All spin blocks are up first, internal lengths are in units of $r_s$, and reported energies use $10^6/(2Nr_s^2)$ for the kinetic factor and $10^6/(Nr_s)$ for the dimensionless Ewald sum. Keep the cell, both twists, projection, spin and energy convention fixed.

## Frozen trials without training

Use Linux with g++, OpenMP, OpenBLAS, Python, NumPy, SciPy and CPU PyTorch for the 3D audit. Run these sequentially. The frozen commands use new seeds reserved for independent verification. Their component evaluators have been tested. The alternate seeds are intentionally unrun.

```bash
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
nice -n 12 bash day/frozen.sh 3d
nice -n 12 bash day/replay.sh build
nice -n 12 bash day/frozen.sh 32
nice -n 12 bash day/frozen.sh cap
nice -n 12 bash day/frozen.sh 30
```

* **BCC54 first.** Use [oracle.py](oracle.py) with [control3](data/control3.json) and the frozen refine state. Inspect oracleexternalA-externalB.json for raw and controlled results and the zero-mean control. The native comparator is `nice -n 12 bash follow/replay.sh verify` with [refine](../follow/data/refine.json), full range and no cusp modification. Budget 1.5–3 hours for the two independent oracle groups of 12 single-thread workers, less than 10 GiB in this run. The native check is separate.
* **128/32.** [Plane](plane.py) with [thirdP](data/thirdP.json) and [thirdS](data/thirdS.json) uses 882 full-mesh coefficients and the signed translation estimators in [sample2.py](sample2.py). Compare both signed proposals, the two fixed final twists, the independent [orbital checks](validation.py) and [winding](locked.py). The latter starts from the other twist. Output prefixes outsideP and outsideS. Budget 1–2.5 hours with 16 threads, about 1 GiB peak per process on this host. The verify jobs alone took 3,494 seconds before wider shifts. The two stripe repeats had autocorrelation factors 1.89 and 1.70, influence variances 1839 and 2147 (µHa/e)² and about 18 and 20 effective samples/s. P gave 1.69 and 1.75, 1625 and 1467, about 56 effective samples/s.
* **128/30 capped gas.** The priority liquid check is the cap stage. This compiles the separately gated scalar and gas libraries, then uses 16 fresh chains per twist, with 2000 warmup and 4096 measured HMC trajectories. Compare to localWC128 at the same final twists. The cap stage takes about 15–35 minutes, with less than 1 GiB expected peak RSS. Treat the uncapped fourth fit as a failed control.
* **30.** Check localGas64, localWC64, localGas128, localWC128 and last128. The fourth polarized gas update is a diagnostic only. Watch for separate populations with extremely low mobility. Exclude the full run if present. Output prefixes outsideGas, outsideWC and lastOutside. Average the two final twists with equal weights. Budget 1–2 hours at the observed range of CPU load and 1–2 GiB RAM. Keep roughly 4 GiB scratch free for these 2D repeats. No large external volume was needed.

## Replay of the reported measurements

For a same-seed replay of just the 3D oracle, use `nice -n 12 bash day/replay.sh oracle`. It fits its own control coefficients. For the full 2D campaign use a separate clean research directory. Tracked small inputs include the older trial parameters. Generated banks and binaries live under work/. The older failed pilot measurements are explicitly excluded from subsequent fits. Avoid running with stale prerequisites. Scripts fitting coefficients update the corresponding JSON in the current research tree.

```bash
set -e
for stage in build banks audits balance recheck direct replacement fresh joint secondfit check2 bridges results \
  twins long2 sound replicate nextfit third walls liquids solids fluids confirm flux wide reproject crossing \
  final32 fluidspin survey order gasrepeat mobility matchflux late gasfull diagnostics axisrun \
  rematch refine64 refine128 echo fourth recover; do
  nice -n 12 bash day/replay.sh "$stage"
done
nice -n 12 bash day/close.sh
```

Budget at least a day for the full campaign, potentially two on a busy host. Allow 20 GiB scratch. The density fits use single-thread BLAS per OpenMP worker. Numerical reductions, triangulations and chain trajectories may differ by platform. The [scan](scan.md) uses the original test stage for the 32 column. [The confirmation](data/final32.json) includes a disjoint repeat. [Direct near-melting trials](data/frontier.json) have multiple rounds of local refits and a fresh repeat. Keep those estimates separate from the original density scan.

After close.sh, use these two additional diagnostics on the selected fourth-fit snapshots.

```bash
nice -n 12 bash day/prior.sh
nice -n 12 bash day/ceiling.sh
nice -n 12 bash day/capfresh.sh
source day/env.sh
research_cpu day/capfinal.py
research_cpu day/capblocks.py
```

The restart scripts intentionally require two different mobility groups. They are tied to the archived failure. If the fourth fit does not exhibit this split, inspect the per-chain movements before designing a corresponding test on another host. Prior and ceiling each use 16 chains per twist. Budget 8–20 minutes for either pair at the observed CPU load.

## Next experiments

1. Repeat the capped gas with longer independent chains at 128/30 and train a cap at 64 without using the 128 test data. Monitor the second gate, spatial mobility, per-chain local energies, the density structure factors and both kinetic forms. Vary the ceiling using training chains only. A failed mixture of histories cannot be fixed by deleting whichever chains have higher energies.
2. Run a matched 128/30 crystal step and retune both spatial orders at 31. Include a common 108-cell comparison and more twists before fitting a size dependence. The collinear singlet integral cannot be used directly on a 120-degree parent.
3. For the lowest moving-node crystal singlet, independently repeat period four with the third stripe parameters, then optimize on period-four data. Give the same budget to the stripe. Verify both translation cosets, the complete raising sum, and the imposed-mode omission. Check competing scalar spin correlations with genuinely rotation-invariant two-bond estimators.
4. On BCC54 keep the recommended full-energy evaluator and the .85 cusp variant separate. Fit new local response around the repaired cusp with all other parameters initialized identically, then use two-support signed comparisons and a fresh absolute run. Preserve the old trial gap and quote the new variational comparison separately.

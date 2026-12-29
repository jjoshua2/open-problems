# Impurity DMRG with shared hopping terms

December 29, 2026 · [Solver and reproduction commands](https://github.com/jjoshua2/verifier/tree/fd266616530f7526df44bcbd9a08809781626288/experiments/impurity) · [Verifier PR #5](https://github.com/jjoshua2/verifier/pull/5) · [15 trials](trials.csv) · [8 research pairs](checks/) · [Log](../../log/2026-12-29-X-impurity-optimizer-Codex.md)

**Use the grouped graph for the next three-orbital star calculation.** It freed enough CPU to increase the bond cap on SOC 19 from 64 to 160 and still finish sooner than the original 64 run. The gap to the published variational total fell by a factor of 15.2 in that comparison. On a larger budget we reached −219.76690555083042. The published value is still lower by 5.4340e−6. All energies here are totals. The calculations are for research only.

## What changed in the solver

The [previous experiment](../impurity-soc-oracle/README.md) changed the order of the sites and made verification cheaper. This test fixes that order and shares the hopping terms **during optimization**. Each bath couples only to the impurity. Hops ending on a common impurity operator can carry their individual coefficients at the bath end and share the rest of their Jordan–Wigner string. The same idea works with the impurity on the left. The [width bound](../../library/code/impurity-order-and-replay.md) is 26 for these three-orbital stars. No coefficient is fitted. Bath-to-bath hopping would require a different construction.

| SOC bath sites per orbital | Bond cap | Completed sweeps | Operator width, stock → grouped | CPU seconds, stock → grouped | Speedup | Energy gap, stock → grouped |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 64 | 9 | 94 → 26 | 82.8 → 39.4 | 2.10× | 1.3424e−4 → 1.3362e−4 |
| 19 | 64 | 9 | 174 → 26 | 252.2 → 59.1 | 4.26× | 6.4600e−4 → 6.3366e−4 |
| 9 | 192 | 13 | 94 → 26 | 306.3 → 115.2 | 2.66× | 1.4085e−6 → 1.3798e−6 |

Each row uses one new run per graph, seed 7290, the same occupied orbitals, even block parity, rephased real variational space, TeNPy mixer and `arms` order. TeNPy 1.1.1 reported final sweeps 9, 13 and 17 for settings 8, 12 and 16. Time is process CPU in `dmrg.run` on a shared CPU with one BLAS thread, excluding build, export and verification. Wall times in the earlier study used different conditions. Optimization trajectories can diverge even with identical matrices. The small energy differences in this table have no replication over starting states.

**What to buy with the time.** SOC 19 at χ=160 and nine sweeps took 166.0 CPU seconds in `arms` and 146.9 in `wings`. Gaps were 4.2391e−5 and 4.7210e−5 respectively. Both beat stock χ=64 in less CPU time. Neither establishes the best order at equal time. At χ=64 an unrestricted complex search within even parity took 71.4 and 122.5 seconds for 9 and 19. Relative to the real search its totals changed by −4.0e−13 and +2.18e−6. Odd-parity real starts finished 0.335 and 0.220 above the benchmarks. These are finite trials. They do not establish the exact ground sector or an exact real symmetry.

## What the higher budgets bought

The gap is the contracted trial expectation minus the best variational total in the pinned [SOC 9](https://github.com/jjoshua2/verifier/blob/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba/instances/Impurity/TB-DMFT-SOC_9.json) and [SOC 19](https://github.com/jjoshua2/verifier/blob/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba/instances/Impurity/TB-DMFT-SOC_19.json) files. Their totals are −112.87177033736539 and −219.76691098485568. The empty per-site fields in the feed do not remove these benchmarks.

| State | Total | Gap | Contracted variance | Check seeds |
|---|---:|---:|---:|---|
| [SOC 9, earlier χ192](checks/soc9/) | −112.87176892887930 | 1.4085e−6 | 8.451e−6 | 7601, 7602 |
| [SOC 9, grouped χ384](checks/new9/) | −112.87177031001056 | 2.7355e−8 | 2.328e−7 | 7621, 7622 |
| [SOC 19, earlier χ192](checks/soc19/) | −219.76689395724685 | 1.7028e−5 | 7.586e−5 | 7603, 7604 |
| [SOC 19, grouped χ192](checks/new19/) | −219.76689413540848 | 1.6849e−5 | 7.431e−5 | 7623, 7624 |
| [SOC 19, grouped χ256](checks/large19/) | −219.76690555083042 | 5.4340e−6 | 2.606e−5 | 7625, 7626 |

Both new high-budget states improved on the earlier trials. The bigger bond cap, and on SOC 9 the extra sweeps, are part of those gains. Entry #84 still has a better total. No claim of a new leaderboard result follows. The exact contraction has no sampling error at fixed tensors. Finite bond dimension, incomplete optimization and floating point still matter.

## Why 512 samples can hide a poor state

On grouped SOC 19 at χ=192 the squared residual from direct contraction was 7.43084e−5. For a normalized state with energy E this equals the squared norm of (H − E)ψ. We took [16 fresh batches of 512 independent draws](residual.jsonl) at seeds 7701–7716, with no burn-in or chains. For each batch we measured the average squared magnitude of the complex local energy minus E, centered on the contracted E. This includes the imaginary component.

- The median batch recovered **11.5%** of the direct result. Pooling 8,192 draws gave **35.8%**. One batch supplied **50.0%** of that pooled sum.
- Every real mean was within 1.65 estimated standard errors of E. Agreement in the mean is a useful implementation check. It cannot establish convergence or calibrate the uncertainty of a variance estimate.
- Rare configurations can dominate the second moment. Exact zeros also matter. Sampling from the squared amplitude can only recover the residual on configurations with nonzero amplitude. These measurements do not separate those effects. Avoid inferring a universal correction factor.

Keep the direct second moment for convergence tests when affordable. If skipped, label it unavailable. The short sampling check is still required. To reproduce the diagnostic, put the pinned preview checkout on PYTHONPATH and run `python residual.py PATH_TO_19_192_STATE.h5 checks/new19/first.json` here. The input must match the archived hash.

## Replay and controls

For new pairs see [the stable launcher](../../VERIFICATION.md#impurity-mps). For historical replay use the [pinned preview instructions](https://github.com/jjoshua2/verifier/blob/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba/RESEARCH.md#impurity-mps-research-preview) with the full checkout at `4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba`. The base label 2.6.2 alone is insufficient. Keep the solver in a separate environment. Run from the scorer root with the appropriate instance and state, for example

```bash
export JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python run_pair.py --instance-file instances/Impurity/TB-DMFT-SOC_19.json \
    --mps /path/to/state.h5 --dir results/soc19-256 --seeds 7625 7626
```

The preview uses the research-stable imaginary-mean rule. The [older pointwise test](../../IMPURITY_VERIFICATION.md) rejects a valid complex example. The cross-check uses a single sampling implementation with independent seeds and 512 samples per measurement. The plan and both scorecards bind the runtime, Hamiltonian, instance and checkpoint. All eight pairs passed with no warnings on the cards. Costs and package versions are in each pair. The following three pairs used `--no-mps-variance` on the unchanged [release assets](../impurity-soc-oracle/README.md#three-queued-checkpoints). This skips only the optional second moment.

| Original entry | Replay total | Replay minus filed total | Seeds |
|---|---:|---:|---|
| [#82](checks/82/) | −112.90428524413691 | +4.26e−14 | 7607, 7608 |
| [#84](checks/84/) | −112.87177033766945 | 0 | 7609, 7610 |
| [#119](checks/119/) | −224.33607130630057 | −2.84e−14 | 7611, 7612 |

- Both TeNPy graphs matched [direct fermion algebra](matrices.txt) on all 4,096 basis states for three permutations with no SOC, complex SOC and rotated real SOC. Worst absolute discrepancy was 1.43e−14 or less. Wrong orbital spin roles fail the control. The [full-size NetKet comparisons](connections.txt) covered 32 configurations on each of four Hamiltonians with both operator implementations, within 8.53e−14.
- The optimizer used Python 3.12, NumPy 2.5.5, TeNPy 1.1.1 and x64. TeNPy warned about the future unit-cell width default. All 15 exports were read back with phases restored. Both full complex verifier operators agreed to 5.69e−14 and total-charge deviations were below 1.8e−13. The stored solver energy can differ. Use the direct contraction.
- Preview checks used NetKet 3.23.0, NumPy 2.5.3, JAX 0.8.3 and one BLAS thread. The generic sparse operator used fewer padded connections despite NetKet's advisory. All 88 impurity and research tests, 17 pair tests including the full Hubbard control, core MPS checks and 108 block comparisons passed. The shared runner's live Git transport had a certificate error here. We used the connector-verified pinned source and tested the cache separately with local Git.
- From the index root run `python3 research/impurity-optimizer/check.py` for offline consistency checks. This verifies the stored comparisons. Recomputing the physics requires the weights. The archive `Impurity-SOC-grouped.zip` holds SOC 9 χ384 and SOC 19 χ192 and χ256 with SHA-256 checksums. Regenerate the trials with the pinned solver above.

**Next test.** Give `wings` the CPU time saved at χ=160 by increasing its cap. Compare with `arms` at that same time, use a second occupation pattern, and retain intermediate states for exact residual checks. Defer a large interacting cell until that comparison establishes which layout to use.

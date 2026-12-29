# Single-electron replay on 184 electrons

**Use this for backend development.** The current launcher still uses research-stable 2.8.0. No production score, sampler budget or entry changed. See the [source and commands](https://github.com/jjoshua2/verifier/tree/f43cfbe21c784db636bade46177514a923e165c3/experiments/heg_replay), [frozen fcc inputs](https://github.com/jjoshua2/open-problems/tree/37437346e2616960fd8d894b0201b7665a86f4bd/research/heg3d-fcc/claude-q15) and [handoff](../swarm/continuum-followup.md).

**Later measurement.** The [4,096-position block and draft comparison](../trained-gas/README.md)
separate the independent signed stencil from the shared forward Laplacian and bill closing checks separately.

## What to reuse

The archived Monte Carlo code already caches one-electron changes. The new independent kinetic calculation reuses this operation on each signed displacement from an unchanged center. It recomputes affected backflow orbitals, refactors **both** determinants and tracks row swaps and negative pivots. Updating just one determinant column would miss changes to other electrons. Rejected moves leave the center unchanged. Rebuild after 100 accepted moves.

| Four CPU threads, compiled vs compiled | Full rebuild | Cached | Ratio |
|---|---:|---:|---:|
| [Archive math](native60.json), 128 chains × 256 moves | 5.876 s | 3.125 s | 1.88× |
| Same build, signed stencils on 20 configurations | 4.706 s | 2.572 s | 1.83× |
| [With -fno-finite-math-only](probe60.json), same moves | 16.424 s | 7.544 s | 2.18× |
| Same second build, signed stencils | 12.979 s | 5.908 s | 2.20× |

Medians of three runs per path, alternating order after warm-up. Both builds matched **all 32,768 decisions**, 16,210 accepts, 16,558 rejects, 4,102 down-spin proposals, 128 cache refreshes, signs and final positions. The largest proposed log difference was 1.71e−10. In the archive build the largest signed ratio difference over 22,080 displacements was 1.28e−11 or less. Two artificial near contacts crossed signs six times each. The artificial contacts test signs only. Matching the center with a zero displacement per electron added work and did not reduce the maximum error on ordinary configurations.

## Cost versus the pinned verifier

The [first comparison](ref60.json) ran alongside other work. The [repeat](quiet-reference.json) ran after our other benchmarks exited. Both used four logical CPUs on a shared Xeon Platinum 8573C host, x64 JAX 0.8.3 and one BLAS thread. The compiled build used GCC, OpenMP, AVX-512, the archive's optimization flags and kapL 5.25. The reference used the packaged state and research 2.8.0 operations in process. Each energy path used the same 16 ordinary positions. The reference used four workers, chunk one. For transitions compare the median of three synchronized single JAX calls with three compiled 184-move intervals amortized per move. The two languages use different random streams. These are small timing samples with substantial host variability.

| Second sampler | Reference | Compiled cache | Factor |
|---|---:|---:|---:|
| First comparison, 128-chain move | 3.413 s | 0.01996 s | 171× |
| Repeat, 128-chain move | 3.244 s | 0.01690 s | 192× |
| First comparison, one complete energy | 3.103 s | 0.13143 s | 23.6× |
| Repeat, one complete energy | 3.384 s | 0.14228 s | 23.8× |

These ratios include compilation strategy, batching, the specialized state and caching. **Do not multiply the ratios together.** The first table isolates caching. The signed energy uses the same step as the reference, plus a separate gradient and potential calculation. The largest difference between total local energies was 7.16e−7 Ha or less. Relative to archived analytic kinetics the largest ordinary error was 6.70e−7 Ha for the cache and 7.15e−7 Ha for JAX. The signed average compiled minus JAX energy was +1.28e−7 Ha total. The gradient kinetic terms agreed to 3.34e−16 Ha. Same-configuration agreement cannot establish absence of sampling bias.

**Budget on this host.** The matched microbenchmarks project 6.21–6.67 hours for the compiled second score. Timing entire retained slices of 128 chains instead gave [4.49 hours on four threads](sweep60-4.json), [4.24 hours on eight](sweep60-8.json) and [4.74 hours on four in the repeat](quiet-sweep.json). The repeat had 78,004 KiB peak process RSS. The comparison process including JAX reached 780,888 KiB. These are different processes and workloads. All three slice timings produced the same 11,689 accepted moves of 23,552, maximum energy error 1.16e−6 Ha and signed mean −5.59e−8 Ha against the compiled analytic calculation on the resulting 128 states. These are repeated timings of the same slice.

The [projection](../heg-reference/budget.py) uses 771,358 transitions and 65,536 energies, minimum burn, no compilation, gates or I/O. **None fits the default four hours.** The archived [timing correction](../swarm/verifier-followup.md) used another machine. Measure a complete block and closing checks on the intended worker before budgeting a pair. Increasing the cap must be disclosed.

## Accuracy at small separations

[Separating the components](comp60.json) resolves the older total-energy discrepancy on 16 ordinary rows. Subtract the 2.8.0 Ewald potential from archived reverse-mode totals. The analytic kinetic term matches within 2.23e−15 Ha. The entire 4.28–4.69e−9 Ha shift is accounted for by the potential. Changing only the Ewald splitting parameter from kapL 4.05 to 5.25 reduced the maximum total gap to 7.09e−14 Ha. At 6.0 it was 4.98e−14 Ha. Maximum log-gradient component error was 9.37e−16. This is evidence for **this** cell. Recheck other sizes and densities.

For the last four crowded archive rows, large absolute differences appear in both rebuilds and cached evaluations. Changing the step shows truncation dominates the worst row. [The step scan](steps60.json) found that combining the estimates at 2h and 4h as (4T(2h) − T(4h))/3 reduced the worst absolute kinetic error from 1.04e−3 to 2.04e−6 Ha. This combination was selected on those data. A smaller step alone amplified roundoff on ordinary positions.

[New geometries](transfer60.json) use one-bohr random perturbations of the first 16 rows and the same three fractional compressions for all 16. The combination was frozen for this check. These configurations share the original state and are not independent Monte Carlo draws.

| Compression | Standard h, maximum absolute error in Ha | Two-step maximum in Ha |
|---|---:|---:|
| 1 | 9.45e−7 | 2.90e−7 |
| 0.9 | 5.93e−6 | 2.03e−6 |
| 0.7 | 2.59e−5 | 3.07e−6 |
| 0.5 | 2.95e−3 | 1.78e−5 |

The second stencil costs another pass. Keep the ordinary step in scoring. Use the slower comparison to troubleshoot high-gradient cases on a separate fixture. Preserve all gate failures and the independent path. No 256-row kinetic gate, full paired run or trained-state variance gain is claimed.

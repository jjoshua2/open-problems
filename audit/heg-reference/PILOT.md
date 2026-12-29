# Signed displacements on 114 electrons

## Recommendation to the fcc integrator

Keep the two kinetic paths distinct. Try the [compensated sum](compensated.patch) on a disposable copy of the **2D pair-motion** kernel before using finite differences of its log amplitudes. This patch only targets the archived `wave.hpp`. The fork's verifier, first local energy and submitted checkpoint remain untouched. This experiment does not test a 3D kernel.

**The most useful next timing is one full one-electron transition on the intended machine.** At minimum burn the second sampler makes 318,318 transitions of 128 chains. To meet four hours the transition must take less than 45.24 ms even with zero energy cost. At 70 ms per energy the transition must take less than 30.83 ms, before overhead. Test this before a full pair. Keep gradients, Ewald and independent packaged-state comparisons. A cache needs separate accepted/rejected proposal tests, including backflow dependencies. Check [budget.py](budget.py) with actual burn and measured costs.

## Matched accuracy checks

The [first timing study](README.md) measured tiled amplitudes. Here the second path evaluates all ±h displacements of 228 coordinates using the compiled sign and log magnitude. It uses the 2.7.2 step of 0.00531736155 bohr, analytical log gradient from the compiled reverse pass and the verifier's Ewald potential. [shifted.py](shifted.py) streams up to 256 displaced rows per call and preserves changes of sign. It refuses nodes and complex-valued states. Its scope is this real signed fixture.

The original kernel adds thousands of terms into a single log magnitude. A small rounding error in the center appears in all 228 second differences. The patch carries the lost low part into the next addition and blocks the compiler from rearranging those operations. The original and modified builds use the same compiler flags, steps and seeds.

| Maximum kinetic discrepancy in total Ha | Original | Compensated |
|---|---:|---:|
| 16 archived ordinary configurations | 5.026e−5 | 1.152e−6 |
| Four archived crowded configurations | 4.590e−5 | 1.755e−5 |
| 48 saved positions from the initial pilot | 7.438e−5 | 2.349e−6 |
| 48 saved positions from the smaller moves | 7.623e−5 | 2.724e−6 |

Archived comparisons use the same [reference and input hashes](README.md#reproduce). On moved positions the comparator is the compiled forward Laplacian. Both methods share the same model and some implementation details. The two builds produced byte-identical positions for the 48 rows in each pilot. There were 44 distinct rows in the first and 48 in the second. The signed mean difference on the latter changed from +2.311e−6 to −3.870e−7 Ha. This does not establish an unbiased estimate. The strict 1e−7 fixture criterion is still missed on some rows. The crowded errors warrant checks against the packaged state on a separate checkpoint before adoption.

## Throughput

CPU affinity 0–3 on a Xeon Platinum 8573C with four OpenMP threads, one BLAS thread, GCC 14.2.0, JAX 0.8.3 and 64-bit arithmetic. The four runs took place on a shared host. Medians below cover the smaller moves, each timed after one discarded window. Every transition includes random displacement, periodic wrapping, the callback and acceptance. These are fixed-step probes from tiled recorded starts, without adaptive warm-up. Each energy timing used 16 moved positions, eight per move family.

| Compensated pilot | All electrons | One electron |
|---|---:|---:|
| Acceptance | 58.8% | 45.5% |
| Seconds per 128-chain transition | 0.08352 | 0.08347 |
| Seconds per full local energy | 0.03570 | 0.22752 |
| Projected hours at minimum burn | 2.06 | 11.52 |

The initial steps gave only 0.26% and 15.3% acceptance. Both pilots measured three windows of 24 moves after discarding the first 24. The projections omit closing gates, additional burn, setup and other overhead. The process peak RSS was about 743 MiB for the smaller-step compensated run. Timings varied across runs. The original tiled benchmark reproduced on this machine at 85.61 ms per 128 log amplitudes, compared with 19.88 ms in the archive. This machine's timings cannot decide feasibility on the original host. No score, mixing, variance reduction or speed advantage from the patch is claimed.

## Reproduction

Use [the frozen source](https://github.com/jjoshua2/open-problems/tree/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion) as SOURCE and the [2.7.2 verifier](https://github.com/jjoshua2/verifier/tree/ada6888ea87cd5bcda24b7ca9c01c42775845916) as V. The original compiler needs AVX-512. Use a trusted clean source checkout without existing shared libraries. Set MOD to a new path. Run in this audit directory. Pick four available CPU IDs for your host.

```sh
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_DYNAMIC=false
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python test_shifted.py
cp -r "$SOURCE" "$MOD"
patch -d "$MOD" -p1 < compensated.patch
for mode in initial short
do
    opt=
    if [ "$mode" = short ]; then opt=--short-moves; fi
    taskset -c 0-3 python pilot.py "$V" "$SOURCE" "original-$mode" $opt
    taskset -c 0-3 python pilot.py "$V" "$MOD" "compensated-$mode" $opt
done
python review_pilot.py
```

[Archived data](timings) include run timings, peak RSS, row differences and SHA-256 of moved positions. [review_pilot.py](review_pilot.py) reads these stored results. [pilot.py](pilot.py) also emits local NPZ files for fresh comparisons. One smaller-move attempt was interrupted by an import error while another local verifier checkout was changing. Its partial fixture is archived separately and excluded. The repeat used an immutable export of 2.7.2.

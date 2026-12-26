# A fresh test of the stripe correction on both Hubbard cells

26 December 2026 · [Frozen plan](https://github.com/jjoshua2/open-problems/blob/5969b65519cc652aeda29402f1e7001a27a15256/research/hubbard-response-edges/ENVELOPE_REPEAT.md) · [Wavefunction and energy identity](ENVELOPE.md) · [6×16 data](newenv16_test.csv) · [6×32 data](newenv32_test.csv) · [Separate raw triple verification](triple-pair/README.md)

**The change passed the three-standard-error test on 6×16 and fell short on 6×32.** Both comparisons improved in the same direction. The plan required both cells to pass, so the joint test failed. These are matched research estimates. Neither submission changed.

When the signed stripe amplitudes cancel, the previous mixed step leaves little room to change the state. We replaced the scale |A| by the average of |A| and the sum of the absolute component amplitudes, holding the response curve fixed. This gives the state more freedom only where the components interfere destructively. The extra gain seems to come mostly from changing the magnitudes.

![Paired energy gains against the submission states and against the mixed step, with one standard error](envelope_gains.svg)

## What each comparison measures

Gains are **reference minus trial in millionths of t per site**. All comparisons within a column use the same new draws. Errors come from deleting one entire chain at a time. The raw sum uses eight positions on 6×16 and three adjacent positions with weights 1, √2, 1 on 6×32. On 6×16 the submitted parent already uses all eight.

| Energy gain | 6×16 | 6×32 |
|---|---:|---:|
| Raw sum over submitted parent | 0 by construction | 275.4 ± 28.4 |
| Previous mixed step over raw sum | 578.2 ± 76.9 | 641.8 ± 61.7 |
| New step over raw sum | 704.6 ± 97.4 | 673.5 ± 66.5 |
| **New step over submitted parent** | **704.6 ± 97.4** | **948.9 ± 75.0** |
| **New step over mixed, primary comparison** | **126.4 ± 38.4** | **31.8 ± 11.6** |
| Gain divided by SE, unrounded data | 3.30 | 2.75 |
| Restore old signs at the new magnitude, over mixed | 118.9 ± 38.5 | 22.9 ± 10.5 |
| Gain from allowing the signs to change as well | 7.5 ± 7.2 | 8.8 ± 5.7 |

The last contrast remains unresolved. A sign changed for at least one origin on 2 and 72 of 3,200 configurations, respectively. The affected origin terms carried only 0.813 and 0.680 parts per million of the new squared norm. A small number of changes can still affect the energy.

## Absolute energy and drift

| State or reference, t/site | 6×16 | 6×32 |
|---|---:|---:|
| Reported [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) and [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) | −0.760047 ± 0.000024 | −0.758635 ± 0.000020 |
| Same parent, sampled here | −0.759779 ± 0.000223 | −0.758479 ± 0.000181 |
| Raw sum, sampled here | −0.759779 ± 0.000223 | −0.758755 ± 0.000179 |
| Previous mixed step | −0.760357 ± 0.000238 | −0.759397 ± 0.000189 |
| New step | −0.760483 ± 0.000241 | −0.759428 ± 0.000189 |

Subtracting the new absolute estimates from the reported PR values gives 436 ± 242 and 793 ± 190 millionths per site, combining errors as independent. Those are different comparisons from the matched gains above. The sampled #287 energy rose by **616 ± 267** millionths between the first and second halves. The raw triple rose by 644 ± 280. The #225 energy fell by 806 ± 442. The paired gain over mixed changed by only −4.3 ± 81.1 and +0.7 ± 23.6. Common motion can cancel in the difference. Jackknife errors do not cover shared initialization bias or poor mixing. The absolute values need independent direct sampling.

## Sensitivity checks

The auxiliary weight λ affects how we estimate the quadratic term. It leaves the wavefunction unchanged. The primary comparison fixed λ = 0.5 before sampling. The signs agree at both other weights. Switching to λ = 1 after seeing the 6×32 result would change the test.

| Gain over mixed, millionths of t/site | 6×16 | 6×32 |
|---|---:|---:|
| λ = 0.1 | 197.6 ± 79.2 | 36.3 ± 20.4 |
| λ = 1 | 104.5 ± 30.2 | 28.7 ± 9.6 |
| New at λ = 0.5 against the older mixed estimator | 126.1 ± 42.3 | 32.8 ± 14.2 |
| Primary, first and second half | 128.5 and 124.3 | 31.4 and 32.1 |
| Least after any single chain deletion | 97.0 | 26.1 |
| Least after any two deletions | 84.8 | 21.0 |
| 95% chain bootstrap percentile interval | [61.6, 210.7] | [10.8, 55.9] |

The last two rows are [additional diagnostics](envelope_stress.csv) run after the primary test. We checked all 780 pairs of omissions and resampled 40 whole chains 20,000 times. These checks keep every chain in the main result. The largest individual normalized weight was 0.0495% and 0.0526%, respectively. The largest absolute edge contribution accounted for 5.27% and 5.38% of their absolute totals. No earlier data enter these tests.

## Checks and replay

The [bridge sampling protocol](BRIDGE_REPLAY.md) used seeds 84061 and 84067. Each of 40 independent chains had 256 component sweeps, 192 discarded two-sweep updates and 80 retained updates with the bridge acceptance correction. We used all eight origins, with one random legal hop per four retained configurations, 800 hops per cell. Kept update acceptance was 90.47% and 95.19%. [Validation](envelope_fresh.py) checked filling, rejected moves, edge schedule, all hop degrees and fermion signs. Maximum logged numerical drift was below 5 × 10⁻¹¹. See the [6×16 draws](newenv16_draw.log), [6×16 measurements](newenv16_measure.log), [6×32 draws](newenv32_draw.log) and [6×32 measurements](newenv32_measure.log).

[Independent NumPy replay](envelope_verify.py) uses the same stored measurements, expands the energy sums differently and literally removes each chain for the jackknife. All 288 values in the [first](newenv16_verify.log) and [second](newenv32_verify.log) checks agreed to within 9 × 10⁻¹⁶. This checks arithmetic. It cannot test whether the chains equilibrated. Use a scratch copy of this directory with the eight archive parts. Run the independent check before regenerating tables.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c newenv16-archive.sha256
sha256sum -c newenv32-archive.sha256
python envelope_verify.py
python envelope_fresh.py
python envelope_stress.py
python -S envelope_plot.py
```

To regenerate the measurements, use a separate checkout without the archived newenv files. Follow the [build instructions](BRIDGE_REPLAY.md) and run the commands below from the study directory. Keep the original results for comparison.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
python fetch.py
bash build.sh
bash build_bridge.sh
python bridge_draw.py 16 --envelope
python bridge_measure.py 16 --envelope
export OMP_NUM_THREADS=2
python bridge_draw.py 32 --envelope
python bridge_measure.py 32 --envelope
```

The full verifier is evaluating the **raw** triple. The corrected trial needs a faster deterministic amplitude and a fallback at singular individual components before a full run is practical. The best immediate check for the incremental effect is a fresh 6×32 comparison with a longer warm-up, independent starts and the same λ = 0.5. Keep the sign-restored control.

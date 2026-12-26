# What the extra stripe positions buy

**Hubbard 6×16 and 6×32, U = 8, 1/8 holes, periodic, 26 December 2026. Research only.** Use all eight translations on 6×16 when accuracy matters. On 6×32 prioritize three consecutive positions with weights 1, √2, 1. The gain from expanding the triple to eight was 53 ± 39 millionths per site, short of the predeclared three-SE threshold. With the same fitted step on both, the difference shrank to 21 ± 41. These comparisons leave room for a smaller real gain.

[Original plan](https://github.com/jjoshua2/open-problems/blob/3437b0f53e59d79df8626f34ba233c02fa30ccfe/research/hubbard-response-edges/BRIDGE_DESIGN.md) · [Reason for the repeat](BRIDGE_REPEAT.md) · [Replay, timing and verifier](BRIDGE_REPLAY.md) · [Earlier direct measurements](DIRECT.md)

**Follow-up.** [The raw triple is being tested with the full verifier](triple-pair/README.md). The [bare-action fit](ACTIONS.md) reuses these samples and gives a second option between the cheap amplitude ratio and the full mixed step.

## Matched comparisons

All gains are **reference minus trial**, in millionths of nearest hopping per site. An uncertainty gives one whole-chain jackknife standard error. Parentheses give that error in the last digits. Energy tables in the CSVs use trial minus reference in t/site. Differences within a column use the same draws. The last column has the single-position #287 parent. Both 6×16 runs use the eight-position #225 parent.

| Trial and comparator | 6×16 first | 6×16 repeat | 6×16 pooled | 6×32 |
|---|---:|---:|---:|---:|
| Eight vs four even positions | 55.3 ± 6.5 | 54.8 ± 5.2 | **55.0 ± 4.2** | 141(15) |
| Eight vs weighted triple | 218(86) | 299(90) | 259(62) | **53(39)** |
| .06 step on eight vs raw eight | 409(31) | 391(39) | 401(25) | 426(31) |
| Mixed step on eight vs raw eight | **531(68)** | **511(88)** | **522(55)** | **587(69)** |
| Mixed vs .06 step on eight | 122(39) | 120(50) | 121(32) | 161(44) |
| Previous ratio on eight vs raw eight | 4.9 ± 3.3 | 14.2 ± 3.5 | 9.7 ± 2.5 | 14.9 ± 3.0 |
| Stronger ratio on eight vs raw eight | −4.5 ± 6.7 | 17.5 ± 7.6 | 6.9 ± 5.2 | 20.5 ± 5.9 |

On **6×32**, the triple alone gained 217.5 ± 28.4 over one position, compared with 158.9 ± 18.4 for two adjacent positions and 270.8 ± 60.4 for eight. The mixed step added 619(68) on the triple. Measured jointly against one position, the gains were **837(76) for the mixed triple** and **858(93) for the mixed eight**. The unfiltered triple beat one position by 225 and 210 in the two halves. All single-chain deletions retained at least 206. The [earlier direct comparison](DIRECT.md) against the reported #287 value is separate.

[First 6×16](bridge16_stats.csv) · [Repeat](rep16_stats.csv) · [Pooled](pool16_stats.csv) · [6×32](bridge32_stats.csv) · [Reproduction audit](bridge_audit.log)

## How far this gets us toward a record

The absolute reference estimates moved enough to affect any external comparison. Each value is in t/site. Each mixed trial uses the fully evaluated fitted curve with [unchanged increments](step_coeff.csv).

| Draws | Matched raw reference | Mixed eight | Reported reference in PR |
|---|---:|---:|---:|
| First 6×16 | −.759394(199) | −.759926(202) | −.760047(24) |
| Repeat 6×16 | −.760070(220) | −.760581(228) | −.760047(24) |
| Pooled 6×16 | −.759732(152) | −.760254(156) | −.760047(24) |
| 6×32 | −.759087(193) | −.759945(211) | −.758635(20) |

The first 6×16 reference was 3.26 combined SE high. We retained it and planned a [second seed with longer warm-up](BRIDGE_REPEAT.md) before drawing again. That reference is 0.10 combined SE low. Changing both warm-up and seed prevents a causal attribution. The pooled mixed value is only 1.31 combined SE below the reported #225 value. The paired gain was much more stable across draws. On 6×32 the single reference itself came in 2.33 combined SE low. The mixed triple was −.759924(200). Do not credit the favorable shift of the reference to the method or add the paired gain to a published value and report it as a measurement.

The matched data support the fitted step, including against the .06 baseline. A check charging the absolute value of every edge contribution reduces the gain on eight to 147(57) for pooled 6×16 and 264(85) for 6×32. The single largest such edge accounts for 3.6% and 10.3% of those costs respectively. This is a sensitivity test. The signed estimator is the physical one. The custom samples and the isolated amplitude tests do not establish an official record. Neither entry changed.

## Lower-cost ideas, including the failures

* **Stronger ratio failed to transfer.** The frozen .035/.010 coefficients passed on 6×32 alone. Even there, the increment over the old coefficients was only 5.5 ± 3.2. At the absolute edge cost the new 6×32 gain fell to 6.5 ± 5.9. Applying it separately before summation showed an apparent 142(133) on the first 6×16 draw. A single edge carried 69% of its absolute cost, and the absolute-cost comparison lost 193(168). Keep the older bounded ratio as the low-cost option. On the three-position 6×32 sum it gained 15.1 ± 2.7 over the unfiltered triple, consistent with the earlier 13.8 ± 1.5.
* **Local motif counts do little.** The [exploratory fit](MOTIF.md) used 24 spin, charge, double-occupancy and plaquette counts on the older direct archives. Its training prediction of 10.7 fell to [3.1 ± 2.7 on pooled 6×16 and 2.5 ± 4.1 on 6×32](motif_test.csv) using eight positions. There is no convincing transfer at this precision.
* **Pay for component energies selectively.** The [new deterministic trial](selected_candidate.py) keeps the full signed sum in the amplitude and in every energy measurement. Only inside the multiplier, replace a component energy by the fixed reference if the magnitude of its weighted amplitude is below 10% of the largest. This can skip expensive Hamiltonian actions. The underlying full-amplitude computation is still required. These tests reuse the archives and are exploratory.

| State | Mean actions per parent | Gain vs raw | Loss vs full mixed step |
|---|---:|---:|---:|
| 6×16 eight, first | 4.95 of 8 | 503(63) | 29(12) |
| 6×16 eight, repeat | 4.93 of 8 | 455(81) | 56(19) |
| 6×32 triple | 2.34 of 3 | 605(62) | 14(13) |
| 6×32 eight | 3.16 of 8 | 596(71) | −9(13) |

The 6×32 eight-position trial used 14.85 versus 31.94 CPU seconds on 80 fixed rows, a 54% reduction. The full triple used 12.69, still cheaper. Restricting to exactly the largest two components cost 88(46) on the 6×32 eight-position sum, and 137(49) and 169(56) on 6×16. The relative cutoff adapts to how many positions actually overlap. [All cutoffs and older direct draws](select_step.csv) · [Timing](selected_timing.log). The size of the observed loss on 6×16 argues against silently replacing the full step there.

## Priority

1. For the next practical full comparison use the [reduced-memory triple](BRIDGE_REPLAY.md) against #287. The older ratio is a small additional candidate. The four-hour default per score was shorter than the measured workload projections on this shared machine.
2. For the larger research gain, accelerate the three-position mixed step. The time spent evaluating its components at every proposed configuration is still prohibitive. Compare the full step to the 10% rule on independent samples, holding the stripe positions fixed.
3. On 6×16 retain the full sum and replicate the absolute energy with standard independent samplers before making a record claim.

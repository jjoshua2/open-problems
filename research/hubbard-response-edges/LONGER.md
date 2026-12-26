# Hubbard stripe checks after 256 warm-up sweeps

**Research only, 26 December 2026.** Both cells still showed lower energies in paired screens. On 6×16, prioritize **a = .06** for the bounded step. Doubling a produced little extra gain in this repeat and much larger uncertainty. On 6×32, three unfiltered positions with weights **1, √2, 1** are the practical lead. A larger filtered gain on that cell still needs an affordable implementation.

[Longer test plan](https://github.com/jjoshua2/open-problems/blob/72335e83f15561883bf2c58ebfc1cf2af16c0a52/research/hubbard-response-edges/LONGER_DESIGN.md) · [All 48 comparisons](longer.csv) · [Three-action experiment](SUBSET.md) · [Original protocol and estimator](JOINT_REPLAY.md) · [Verifier status](pair-evidence/README.md)

## What repeated

Positive numbers are **millionths of t per site saved** against the corresponding unfiltered submitted state, with one delete-a-chain standard error in parentheses. Compare the two columns as separate research samples. The new runs also changed seeds, so the differences between columns cannot be attributed to warm-up alone. All filtered rows here use τ = 1.5.

| State | [130 sweeps, 933](JOINT.md) | 256 sweeps, 1619 or 1613 | 256 sweeps with absolute edge cost |
|---|---:|---:|---:|
| 6×16, eight, .06 | 461(53) | **399(61)** | 244(54) |
| 6×16, four even, .06 | 410(49) | **359(59)** | 207(53) |
| 6×16, eight, .12 | 689(146) | 407(224) | −210(191) |
| 6×16, four even, .12 | 614(133) | 362(217) | −246(185) |
| 6×32, two, no filter | 216(50) | 203(39) | same |
| 6×32, three, no filter | 313(73) | **285(61)** | same |
| 6×32, eight, no filter | 481(114) | 422(145) | same |
| 6×32, two, .06 | 531(68) | **726(71)** | 527(68) |
| 6×32, three, .06 | 619(87) | **802(86)** | 603(83) |
| 6×32, eight, .06 | 788(125) | **907(172)** | 724(164) |

The last column uses the absolute value of each signed hopping penalty. It is a sensitivity analysis and still has sampling uncertainty. In the CSV the sign convention is candidate minus parent, so a negative delta is a gain.

**6×16.** All comparisons use the actual eight-position [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) as reference. Doubling a improved the eight-term point estimate by only 9(166) on 1619 and the four-term point estimate by 2(162). The .06 step gained 434 and 361 in the two halves for all eight. Removing any single chain left at least 361 to rounding. With four even positions the .06 step retained about 90% of the full gain, at a cost of 39(6) relative to eight. Without filtering, four even positions lost 42(6) to the submitted state.

**6×32.** The reference is the single stripe of [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287). Computing the three-position comparison with every component energy gave 285.5(60.6), compared with 291.8(68.0) using [three selected actions](SUBSET.md) on the very same draws. The extra gain over the pair was 82.1(23.4) with all actions and 61.5(35.0) with the subset. All 1,920 selected actions agreed exactly with the recomputation on this machine. Across the 5,120 signed amplitudes, no signs differed and the maximum log-magnitude discrepancy was below 1.34 × 10⁻¹⁰.

The filtered pair gained 673 and 781 in the two halves on 1613. The filtered eight gained 600 and 1,239. The extra 181(123) for eight over two is less certain than either gain over one. The largest sampled hop accounted for 13.5% and 11.3% of their respective absolute edge sums. Keep both halves. Secondary larger steps yielded higher point estimates in this run, including 1,200(295) with eight at .12. The gain beyond .06 was only 293(159), and 933 gave little evidence of that increase. Do not select a step by the largest observed number.

## Absolute energies and scope

| New sample | Sampled baseline | Sampled trial | Existing entry |
|---|---:|---:|---:|
| 6×16 eight, .06 | −0.759902(415) | −0.760300(426) | −0.760047(24) |
| 6×32 three, unfiltered | −0.758234(340) | −0.758519(345) | −0.758635(20) |
| 6×32 two, .06 | −0.758234(340) | −0.758960(360) | −0.758635(20) |
| 6×32 eight, .06 | −0.758234(340) | −0.759141(401) | −0.758635(20) |

On this sample the **absolute** three-position estimate is above the previously reported #287 energy. The **paired** comparison improves because the same sample also put the original stripe high. Treat the difference as a research lead. No improved absolute entry energy is established. The unfiltered three-position prescription does not require local energy inside each amplitude. The bounded step does, which is much more expensive under the verifier.

Each cell uses 20 independently started chains and 32 saved draws per chain, three sweeps apart. The research sampler and the pinned verification run are separate. We retained the full 640 draws per cell and one uniformly drawn allowed hop on one random member of each pair of draws, 320 edges per cell. Acceptance fractions were .12590 on 6×16 and .12863 on 6×32. On the saved draws the largest sampled versus rebuilt log errors were below 1.6 × 10⁻¹³ and 4.3 × 10⁻¹² respectively. Equilibration, rare hops, variable signs, multiple comparisons and ratio bias remain limitations.

## How much can a couple of chains change the result?

[All contrasts](stress.csv) · [Code](stress.py) · [Replay](stress.log). As a retrospective check we dropped every pair of chains, then resampled the 20 whole chains with replacement 20,000 times, separately for each cell and seed. Every replicate retained the matching of estimates on the same configurations. The table gives the gain in millionths of t per site on the longer samples. The last column contains the 2.5th and 97.5th percentiles. These intervals are descriptive. They do not adjust for all the trials or reveal a mode missed by every chain.

| Comparison | Gain | Range over all 190 deletions of two chains | Bootstrap interval |
|---|---:|---:|---:|
| 6×16 eight, .06 vs #225 | 399 | 339 to 446 | 284 to 518 |
| 6×16 eight, .12 over .06 | 9 | −142 to 164 | −305 to 338 |
| 6×32 two vs #287, unfiltered | 203 | 163 to 228 | 135 to 283 |
| 6×32 three vs #287, unfiltered | 285 | 222 to 325 | 178 to 408 |
| 6×32 three over two, unfiltered | 82 | 59 to 99 | 39 to 128 |
| 6×32 two, .06 vs #287 | 726 | 648 to 765 | 601 to 870 |
| 6×32 eight, .06 vs #287 | 907 | 742 to 1,077 | 575 to 1,238 |

The advantage of the unfiltered triple over the pair also stayed positive for all 190 deletions on 933, with a minimum of 69. For both lengths the .06 correction on eight positions stayed positive for every such deletion on both runs even in the absolute edge sensitivity analysis. On 6×16 the extra gain from .12 on 933 did not replicate convincingly on 1619. These checks use the all-component estimates.

## Reproduction

[Analysis](longer.py) · [Output](longer.log) · [6×16 sampler](fresh1619.log) · [6×32 sampler](subset-sample.log) · [Full 6×32 actions](expand1613.log). In the first preliminary 6×16 replay the shared diagnostic divided zero by zero when asked for the largest share of an absent edge penalty. The final replay checks the unfiltered penalty is zero and leaves that diagnostic blank. All numerical entries must be finite. A clean replay with warnings treated as errors reproduced all four analysis tables and three logs byte for byte.

| Archive | SHA-256 |
|---|---|
| [16_1619_fresh.npz](16_1619_fresh.npz) | 8eace70dd2c1ee02adba71dac6f2612b00a13ba7200c608e334ddbc3066186e8 |
| [subset1613.npz](subset1613.npz) | c661ea6b2bb00ba9847795c6c144b27769b6960d2f90c0599a057efa383731fe |
| [32_1613_fresh.npz](32_1613_fresh.npz) | c86ad9d5c8365a3ba8179156c13dc92fa097262746cd4c7a821229f8752aeb18 |

From a clean copy with archived data, the following use only NumPy.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -Werror subset.py
python3 -Werror subset_results.py
python3 -Werror longer.py
python3 -Werror stress.py
~~~

To generate new trajectories use a separate directory with the pinned [checkpoint setup](JOINT_REPLAY.md) and compiled sampler. Keep the three-action archive in place when expanding the same set of 6×32 draws. The longer run adds all actions and new neighboring configurations.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE
python3 complete_edges.py 16 1619 256
python3 subset_sample.py
python3 expand1613.py
~~~

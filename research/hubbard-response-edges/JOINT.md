# Combining stripe translations and a bounded local-energy step

**Research only, 26 December 2026.** On fresh chains, both changes helped on 6×32. The best inexpensive lead is a sum of **three** translated amplitudes with weights **1, √2, 1**. It uses the current 6×32 checkpoint and no local energy at inference. On 6×16, four alternating translations plus a bounded correction retained most of the full correction's gain. Computing that correction on every proposed configuration remains expensive.

[Original test plan](JOINT_DESIGN.md) · [Energy differences](joint.csv) · [Estimator checks](extra.csv) · [Implementation and replay](JOINT_REPLAY.md) · [Error forecasts on small cells](GAP.md)

## Paired gains over the actual entries

Numbers in the next tables are **millionths of t per site saved**. A positive gain means a lower energy. Parentheses give one delete-a-chain standard error in the same units. CSV files report signed changes in t per site, so their signs are opposite. The reused column combines 735 and 791. The fresh column uses 933 only.

| Cell and candidate | Reused | Fresh | Fresh comparison |
|---|---:|---:|---|
| 6×16, four even shifts, a = .12 | 645(116) | **614(133)** | #225, all eight shifts unfiltered |
| 6×16, all eight, a = .12 | 680(115) | **689(146)** | #225 |
| 6×16, all eight, a = .06 | 432(39) | **461(53)** | #225 |
| 6×32, two adjacent, a = .06 | 520(45) | **531(68)** | #287, one shift unfiltered |
| 6×32, three weighted, a = .06 | 608(60) | **619(87)** | #287, exploratory |
| 6×32, all eight, a = .06 | 777(103) | **788(125)** | #287 |

Both primary comparisons met the [preselected three-SE criterion](https://github.com/jjoshua2/open-problems/blob/d30686971b04393a007d252736ff4cffddc819f8/research/hubbard-response-edges/JOINT_DESIGN.md). The three-term choice came from a separate exploration. No full verifier pair has certified these numbers.

**Do they add?** Against the unfiltered pair the 6×32 corrected pair gained 315(35) on the fresh chains. Against the filtered single it gained 200(47). The two improvements overlapped by 16(6), compared with 20(14) on the reused chains. For eight terms the corresponding overlap was 25(20) on the fresh chains. Subtract the overlap when estimating the combined benefit. All differences use the same configurations and edges.

**What survives the cost cut?** On 6×16 the four-term version lost 75(36) to the filtered eight on 933 and 35(12) on the reused chains. It retained about 89% and 95% respectively of the point estimate for the gain. Without the correction it loses 49(5) on 933 to #225. Dropping four terms alone is not an upgrade.

### Absolute estimates and uncertainty

| Fresh 933 comparison | Sampled parent | Sampled candidate | Published parent value used as center |
|---|---:|---:|---:|
| 6×16 four, a = .12 | −0.760336(450) | −0.760950(497) | [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) −0.760047(24) |
| 6×16 eight, a = .12 | −0.760336(450) | −0.761025(512) | same |
| 6×32 two, a = .06 | −0.758748(363) | −0.759279(340) | [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) −0.758635(20) |
| 6×32 eight, a = .06 | −0.758748(363) | −0.759536(331) | same |

The sampled parent and candidate fluctuate together. Comparing independent absolute values throws away that correlation. The entry figures are the teams' reported full-budget measurements. The study has much less precision on absolute energies. All table comparisons are within a cell and a single sampling protocol.

* The early and late halves gained 473 and 755 for the four-position 6×16 test and 546 and 517 for the two-position 6×32 test. Removing any single chain retained at least 547 and 478 to rounding. The largest single sampled edge contributed 6.6% and 8.7% of the respective absolute edge totals. Candidate weight concentration fractions were .866 and .990. Neither statistic establishes mixing.
* Replacing each hopping penalty by its absolute value leaves 498(68) on 6×32 with two positions. The 6×16 four-term a = .12 margin shrinks to 21(133). The smaller a = .06 still gains 261(46) with four terms on 6×16 under this sign-agnostic test. This sensitivity matters when assessing the larger step.
* The [701 radius scan](radii.csv) motivated a secondary test doubling both the radius and its width to a = .12 and τ = 3. Fresh gains were 562(85) with eight terms on 6×16 and 591(92), 845(145) with two and eight on 6×32. The last gain exceeds the smaller-step result by only 58(40). At fixed τ = 1.5, doubling a on the 6×32 pair lost 11(74) relative to .06. Keep the smaller step as the 6×32 control.
* These screens use 20 independently started chains per run, 32 samples per chain, 130 discarded sweeps on 933 and three sweeps between draws. Thirty percent of proposals attempt spin exchange. One uniformly chosen allowed hop on one random draw per pair of draws gives 320 edges per seed. The proposal is used only in the estimate. No trimming. Autocorrelation within each chain is preserved by deleting whole chains. Equilibration, rare events, ratio bias and testing many alternatives still matter.

## A cheaper candidate from the momentum spectrum

Let T translate the long direction one site, including the fermion permutation sign. The stripe repeats after eight steps. A polynomial in T multiplies momentum component k by its value at exp(2πik/8). The [measured sectors](modes.csv) explain why the same compressed sum need not work on both cells.

On 6×32, k = ±3 carried 6.07% of the fresh norm and cost 1783(415) per unit sector weight compared with the single stripe. The k = 4 sector carried only 1.14% but cost 3691(815). The polynomial

$$
P(T)=1+\sqrt{2}T+T^2
$$

vanishes at k = ±3. Its squared response at k = 4 relative to k = 0 is about .0294. This removes expensive components while retaining most of the k = ±1 sector. On 701 the lowest generalized eigenvector for the best three-site support gave normalized weights (.29267, .41465, .29267). The analytic weights normalize to (.29289, .41421, .29289). Their fresh energy estimates differ by less than one millionth.

| 6×32 with no local-energy evaluation inside the amplitude | Reused gain vs #287 | Fresh gain vs #287 |
|---|---:|---:|
| Two adjacent positions | 179(31) | 216(50) |
| Three with weights 1, √2, 1 | **261(48)** | **313(73)** |
| Four consecutive with polynomial (1 + T)P(T) | 289(54) | 345(80) |
| All eight | 427(98) | 481(114) |

The third term adds 82(18) on reused chains and 97(23) on fresh chains over the adjacent pair. The fourth consecutive term adds only 32 to the fresh point estimate with another determinant to score. Use the three-term host if timing permits. The two-term host is the first full verification target. On 6×16, summing only the even positions projects onto k = 0 and 4. The k = 4 norm is only .093% before projection, yet its energy penalty of 20278(1959) accounts for the remaining 49(5) gap after renormalization.

The [window search](windows.py) forms the eight-by-eight overlap and Hamiltonian matrices from signed translates on the same orbit, then solves on each support containing shift zero. It keeps nonnegative lowest eigenvectors. Some support sizes have no qualifying interior optimum. These fitted weights use only 701. The analytic windows and the four-term product are additional research comparisons.

## Estimator follow-up

The [two-endpoint analysis and timing probe](EDGE_CONTROL.md) reuse the same samples. Conditioning on the unordered hop slightly reduced some standard errors. The simple cross-term substitution raised all four headline standard errors. Keep the original comparisons above.

## What failed

**Matching the teacher more closely raised the energy.** We regressed the eight-position amplitude on simple invariant features of two, three or four available amplitudes. Training used 701 only. On 933 every model increased the normalized squared overlap with the eight-position target. Every model also raised the estimated energy relative to the corresponding partial sum. For example, the four-position 6×32 fit reduced the squared-overlap deficit from .03862 to .03241 and **lost 136(33)**. The three-position fit **lost 382(61)**. The [same features fitted to the energy](energy_fit.csv) limited the observed fresh changes to about two millionths or less in magnitude. That is too small to recover the missing gain. [Overlap comparisons](distill.csv).

**Scalar and parameter shortcuts.** The [scalar response tests](curvature.csv) altered the existing response with bounded powers. No material improvement survived. Changing the two [smoothing times](scale_test.csv) separately or together and averaging [phase-aligned parameters](blur_test.csv) failed to produce reliable gains. Some of the latter steps changed signs and placed over half the absolute edge estimate on one observation. Treat their large estimates as unstable. Changing the nodal support can also invalidate a multiplier-based comparison. Future tests of moving nodes need samples from both states or a common distribution covering both. No such step is promoted here.

The evidence favors keeping the simple translation polynomial for a practical implementation. A cheaper approximation to the bounded step should be judged on paired energy and hopping penalties, including fresh chains. Squared overlap alone was misleading even when it improved consistently.

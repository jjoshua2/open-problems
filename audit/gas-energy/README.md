# BCC 64 and FCC 136 energy comparisons

[Reproduce](REPLAY.md) · [BCC measurements](bcc/report.json) · [FCC screen](screen/report.json) · [FCC confirmation](fcc/report.json) · [FCC tail sensitivity](fcc/tails.json)

**Keep both fits. Neither result establishes a new record over our
open entries.** BCC gained on the same configurations in both sampling
directions, but its independent comparison reached only 1.63 standard
errors. FCC cleared its paired threshold by 0.00051 µHa/e, a margin
sensitive to rare samples. The absolute estimate is higher than #465.

![Comparison of BCC direct and paired gains and the FCC screen and confirmation. Both independent BCC intervals are much wider than the paired ones.](gains.png)

All energies are µHa per electron. A positive gain means the trial is
lower. Errors are nominal, with the warnings below. These are solver
measurements. The older listed targets are the targets in the index
snapshot. Neither replaces the stronger open submission as a baseline.

## BCC 64

**Use the joint fit as a parent. Budget the absolute comparison separately.**
At rs 100 with 64 up spins, we measured the original
[#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
and [joint motion and amplitude fit](../gas-refit/README.md#bcc-64)
independently, with 64 chains and 131,072 direct energies each.
On every fourth measured configuration we also scored the opposite
state, giving 32,768 paired observations in each direction.

| Comparison | Parent | Joint | Gain ± SE |
|---|---:|---:|---:|
| Fresh direct runs | −7696.31847 ± 0.02882 | −7696.38553 ± 0.02936 | +0.06706 ± 0.04113 |
| #457 quote vs fresh joint | −7696.383 ± 0.063 | −7696.38553 ± 0.02936 | +0.00253 ± 0.06950 |
| Paired on parent | −7696.30753 | −7696.36093 | +0.05340 ± 0.01328 |
| Paired on joint | −7696.36155 | −7696.40068 | +0.03913 ± 0.01424 |

The paired rows use subsets of the direct data and reweight one of
the two states. Each error uses the larger of the chain jackknife and
blocking estimates. Never count these as additional independent runs.
The direct estimate uses the larger error per arm, combined in quadrature.
The older listed −7680.3 ± 0.2 is higher by 16.086 ± 0.202.

**What changed.** The [earlier parent test](../gas-replica/README.md#bcc-64)
had a direct SE of 0.0633. The new one is 0.0288. The two fresh
direct estimates still fall short of the [two-error requirement](../../claims/X-bcc64-direct100.md).
Both time halves favor the trial (+0.0777 and +0.0564), as do lattice
and uniform starts (+0.0411 and +0.0930). Leaving out any single chain
keeps the independent gain between +0.0570 and +0.0772.
On the joint density, the paired gain falls from +0.07198 ± 0.01943
to +0.00617 ± 0.02194 across halves. Retain the late data.

**Diagnostics.** Lattice R-hat was 1.00152 and 1.00156. Correlation
times were 8.23 and 8.04 blocks, longer than the direct sampling stride
of two. Kinetic checks differed by 0.77 and 1.50 errors. Both direct
runs warned on tails (Hill 2.72 and 2.54). No relative sign flips.
[Chain arithmetic](bcc/chains.json) · [Extreme checks](bcc/stress.json)
· [Attempts and decisions](../../log/2026-12-30-X-bcc64-direct100-Codex.md).

**Next test.** At an actual gain of 0.05, two equally precise independent
estimates each need SE below 0.01768 to exceed two combined errors.
The fresh direct uncertainty implies roughly 2.7 times as many observations
per state just to reach that threshold if variance and mixing hold.
A higher-powered study needs more. Repeating only the candidate against
the old 0.063 uncertainty cannot settle a 0.05 difference. Keep the cross
checks and watch the late joint-density result. The [rs 125 transfer](../../claims/Q-21.md)
is a different question. The [held-out gradient control](../gas-stein/README.md)
on these observations did not tighten the direct comparison.

## FCC 136

**The sampler passed. The amplitude gain is promising and fragile.**
We used the original [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
at rs 30, 85 up and 51 down, and the [frozen robust update](../gas-order/README.md#fcc-136).
All configurations came from the parent density. The trial energy is
self-normalized reweighting on exactly those positions. The two tests
use separate seeds. No prior draws enter the decision.

| Test | Chains × energies | Direct parent | Reweighted trial | Paired gain ± SE | Required gain |
|---|---:|---:|---:|---:|---:|
| [Screen](../../log/2026-12-30-X-fcc136-swap-energy-Codex.md) | 16 × 256 | −22654.802 ± 0.878 | −22654.849 ± 0.879 | +0.04706 ± 0.02706 | >0.08117 |
| [Confirmation](../../log/2026-12-30-X-fcc136-swap-confirm-Codex.md) | 32 × 512 | −22653.947 ± 0.418 | −22653.986 ± 0.421 | +0.03963 ± 0.01304 | >0.03912 |

The trial is **0.994 ± 0.758 higher** than the #465 quote of
−22654.98 ± 0.63. It is 214.986 ± 0.817 lower than the older listed
value. A [separate strict recheck of the parent](../../log/2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md)
gave −22655.49 ± 1.21. These absolute measurements are compatible
with each other. A change this small is visible chiefly in the paired test.

**Mixing.** Start each bank deliberately far apart in spin order D.
After mixed launch and the spin permutation, discard 128 fixed cycles.
Run 2,048 further cycles, each with ten drift moves, two plain moves
and eight symmetric opposite-spin exchange proposals. Track D, the
signed amplitude ratio and the parent log on every cycle. In confirmation
18.35–18.65% of swaps were accepted.

| Confirmation diagnostic | Full R-hat | First half | Second half | Bulk ESS |
|---|---:|---:|---:|---:|
| Signed amplitude ratio | 1.00219 | 1.00300 | 1.00786 | 12,966 |
| Short-range spin count D | 1.00177 | 1.00320 | 1.00887 | 11,646 |
| Parent log magnitude | 1.00045 | 1.00105 | 1.00135 | 30,042 |

The first and second independent 16-chain groups gained +0.05989 ±
0.01715 and +0.01929 ± 0.01248 by chain jackknife. High and low starts
gained +0.02093 ± 0.01190 and +0.05834 ± 0.01766. All signs were
retained, with zero relative flips. The [packaged checks](fcc/stress.json)
reproduced all three selected extremes within 7.3e−8 µHa/e in total energy.

**Why this is a screening result.** The chain jackknife SE was 0.01107
and blocking gave 0.01304. The primary gain is 3.04 times the larger
error. Parent energy tails warned (Hill 2.55). The gain's influence
has Hill estimates 1.54–1.96 across seven cutoffs. The cutoff dependence
makes the uncertainty hard to quantify.
Eight of 16,384 draws account for 34% of the sum of squared influences.
The fixed Hermitian correction has a variance ratio of 0.80 with a
descriptive interval of 0.64–1.01. The kinetic control made variance
3.44 times larger. Keep the raw estimator primary.

**Post hoc deletion test.** Each chain deletion maintains the sign
required by the [plan](../../claims/X-fcc136-swap-confirm.md). The gain
ranges from 0.03492 to 0.04360. Recomputing the full significance threshold
is a stricter sensitivity question. Upstream blocking keeps only the
last power-of-two window. With 31 × 512 draws, this uses just 8,192
of 15,872 for the blocking error. The point estimate still uses every
remaining observation. Holding the original block length of 32 measurements
fixed uses all remaining observations. Then **14 of 32** deletions
clear the gain threshold, with gain/error ratios of 2.65–3.31.
[Calculation](energy_tails.py) · [All deletions](fcc/tails.json).

**Next test.** Freeze both states and reverse the sampling density.
Score the trial directly and reweight the original parent. Use fresh
opposed starts, retain the swaps and all tails, and monitor the inverse
signed ratio. Do not pool directions to rescue a miss. Keep #465 in place.

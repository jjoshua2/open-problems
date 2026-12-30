# BCC lattice order and FCC gradient stability

[Commands and statistics](REPLAY.md) · [Earlier refits](../gas-refit/README.md) ·
[Binary regression](../gas-transfer/COMPILER.md) · [Later launch and longer-chain tests](../gas-warm/README.md)

Gains are **parent minus trial in µHa per electron**. Positive lowers the
energy. Errors are jackknife estimates over whole chains unless labeled
otherwise. These are diagnostics with fixed sample budgets. The public
entries remain unchanged.

## BCC 64

**Keep the existing warm-up. Use longer production trajectories when
checking lattice order at rs 100.** After 1,400 plain moves the uniform
chains had mean order 0.121 and the waiting ordered chains 0.291. After
100 drift and 50 plain moves together, means were 0.147 and 0.157. The
run still completed the full 500 drift and 250 plain warm-up moves.

![Means for ordered and uniform chains converge during mixed warm-up and fluctuate around 0.155 over 1024 blocks](bcc/order.svg)

Order here is the mean intensity of six density waves at the lattice
wavevectors. Translating the entire crystal leaves it unchanged. A
chain can have a typical energy while retaining some memory of how
strongly its electrons were ordered. In the pilot the order correlation
was 0.73 after one block, 0.13 after eight and 0.02 after sixteen.

| Sample | Chains × blocks | Order R-hat | Order correlation time in blocks | Log amplitude R-hat | Between-chain log variance explained by order |
|---|---:|---:|---:|---:|---:|
| [Parent](bcc/bcc-order.json) | 48 × 256 | 1.0262 | 7.38 | 1.0249 | 70% on fit data |
| [Joint fit](bcc/direct-order.json) | 64 × 320 | 1.0171 | 7.31 | 1.0116 | 62% |
| [Longer joint pilot](bcc/pilot-order.json) | 24 × 1,024 | 1.0070 | 7.48 | 1.0041 | 74% |

The first two rows reanalyze existing chains. We froze the linear
relationship between order and log amplitude on the first row and
applied it to the next two. On the long pilot it reduced the residual
log-amplitude R-hat to 1.0017. This is a diagnostic of what moves
slowly. All weights and scores still use the untouched wavefunction.

**Short runs can show this warning even after the start groups agree.**
On the same new trajectories, the order R-hat was 1.030 at 128 blocks,
1.015 at 320, 1.009 at 512 and 1.007 at 1,024. The rough finite-length
estimate from the correlation time alone is 1.006 at 1,024 blocks.
The new start groups averaged 0.15459 and 0.15599, separated by 1.09
chain errors. Late minus early quarter was −0.00068 ± 0.00159.
This supports slow fluctuations after settling. It cannot exclude
unvisited modes or justify shortening warm-up.

**No decisive energy gain.** We evaluated both states every fourth block.
The [pilot](../../log/2026-12-30-X-bcc64-order100-Codex.md) gave
**+0.0370 ± 0.0355** on 6,144 paired positions. The start groups differed
by 0.0572, of which a linear relation with order predicts only 0.0025.
The gain fell from +0.0758 in the first half to −0.0024 in the second.
The paired change was −0.0783 ± 0.0608. The earlier direct experiment
showed a change of −0.0193 ± 0.0518. The data do not resolve a drift.
The combined diagnostic warns on sample and chain counts. Each 12-chain
subset separately fails the chain-count threshold. Keep the three
measurements separate.

For planning, the larger blocking error of 0.0468 suggests about
135,000 paired positions at this stride for a target error of 0.01,
assuming inverse-square-root scaling. Treat this as a planning estimate. A 128-chain design with at least 1,056 measured positions
per chain would approach that precision while permitting separate
checks by start. A fresh reservation and independent checks would be
needed. Keep [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
unchanged.

## FCC 136

**One training chain could reverse the ordinary gradient fit at rs 30.**
We changed how the 12 lift coefficients are fit. Both trials used
the same curvature, regularization and limits on wavefunction changes.
The [Huber objective](robust.py) limits how far an unusual chain
can pull the gradient estimate. The same raw energy estimator scores
both candidates, with no clipping.

| [Training diagnostics](fcc/fit.json) | Ordinary mean | Robust |
|---|---:|---:|
| Lowest direction cosine when one chain is omitted | −0.747 | +0.998 |
| Folds with positive forecast | 2 of 4 | 3 of 4 |
| Average held-out quadratic forecast, µHa/e | −0.109 | +0.142 |
| Effective weights on 1,536 spent training rows | 1,534.8 | 1,534.7 |

These are forecasts. The worst ordinary omission was chain 19
(zero-based), containing a parent energy deviation of about 3,068.
The robust fit gave chains 14 and 19 only about a tenth of the usual
weight during gradient estimation. The two final fits still produced
closely related ratio changes (correlation 0.969). The robust forecast
was dominated by one fold at +0.687 and fell below the 0.5 criterion
for a larger run. Both fits passed the [compressed-pair checks](fcc/numerics.json).
The prior failure remains in the [old archive](../gas-transfer/fcc/check-refit.json).

| [Fresh test](fcc/results.json) on 512 positions from [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) | Gain in µHa/e, nominal error |
|---|---:|
| Ordinary update against parent | +0.1606 ± 0.2099 |
| Robust update against parent | +0.1550 ± 0.2158 |
| Robust update against ordinary | −0.0056 ± 0.0139 |

**One observation changes the conclusion.** The robust gain splits
exactly into +0.022 from averaging local energy differences and +0.133
from moving probability between positions. At the first retained
observation in chain 3, the parent energy was −25,164.63. Giving this
position just 4.59% more than average weight contributed +0.225 to
the second term, larger than the entire gain. This is why even 511.6
effective weights out of 512 cannot guarantee a precise comparison.

Omitting that observation for diagnosis gives −0.069. Omitting its
whole chain gives −0.042. The raw influence tail estimate was 1.76
and its R-hat was 1.082. Treat the errors as unreliable. Keep the
[untrimmed result](../../log/2026-12-30-X-fcc136-robust-Codex.md) and
[extreme checks](fcc/stress.json) together. These sensitivity calculations
are diagnostics only. No observation was removed from the reported gain.

**Keep the bounded fit and the leave-one-chain diagnostic. Park both
directions.** The next useful test is to check on independent training
chains whether large local energy deviations occur disproportionately
near warm-up. Predeclare the burn lengths and measure the distribution
of weighted energy contributions as well as the weights. Do not select
a burn length by looking at which one gives the lowest energy. The
pilot does not establish a rare-event rate or a warm-up bias.

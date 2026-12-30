# BCC 64 at rs 80 after the sampler repair

**The fourth round improved on the frozen #431 state by 0.1135 ± 0.0294
µHa/e in a [fresh paired comparison](#fresh-result-on-the-frozen-fourth-round).**
The linear order-dependent move was too small to pursue in this form.
This is research evidence. The absolute energy still has tail warnings.

**Follow-up.** The [amplitude and motion comparison](../gas-transfer/README.md)
reuses the original held-out chains here. A separate transfer on fresh rs 100
chains missed its gate. Keep the full fitted rs 80 state for further checks.

This is a controlled retry of two ideas from [E-436](../../log/2026-12-25-X-gas-crystals-3d-Claude.md)
on the fully polarized three-dimensional crystal. The old compiler settings
changed **relative** amplitudes, so the [precision audit](../heg113/PRECISION.md)
called for new Markov chains. The original trial weights and the QMBL entries
stay frozen. All energies below are in **µHa per electron**.

## What the parent establishes

| Check | Estimate | Evidence |
|---|---:|---|
| [Indexed listing](../../data/progress.csv) | −9,408.60 ± 0.10 | Target in the December 29 snapshot |
| Open [#431](https://github.com/quantum-many-body-leaderboard/open-problems/pull/431) | −9,441.763 ± 0.122 | Earlier single accelerated run, 65,536 observations |
| Fresh ordered starts | −9,441.778 ± 0.218 | 32 chains × 192 observations |
| Fresh uniform starts | −9,442.234 ± 0.254 | 32 chains × 192 observations |
| All fresh starts | −9,442.006 ± 0.169 | 12,288 observations, chain SE. Blocking SE is 0.217 |

The parent is the same checkpoint in all four sampling rows. Treat the
0.243 gap to #431 as repeat noise (1.17 combined chain errors). The larger
gap to the listing was already present in #431. The [balanced entry](https://github.com/quantum-many-body-leaderboard/open-problems/pull/434)
uses the same spatial state. It adds no independent evidence.

The two starts ended 1.36 combined errors apart and had mean density-wave
order 0.1241 and 0.1228. The kinetic estimators agreed within 0.39 SE.
[Early diagnostics](prefixes.json) failed at 32, 64 and 96 steps. At the
fixed endpoint energy R-hat was 1.0049, log-amplitude R-hat 1.0355 and
order R-hat 1.0371. The [full parent report](parent.json) still warns on
mixing, effective sample size (7,881 bulk) and modes (12.5% of chains
with higher median log amplitude). The ordered group warns on tails and
the uniform group on settling. All observations count. The test supports
screening closely related states. The absolute energy needs a longer run.

## Paired test

We fitted on 32 chains, froze the three trials and kept the other 32 chains
for evaluation. Each split includes 16 chains from each start. Both splits
shared warm-up adaptation. The [claim](../../claims/X-bcc64-strict-retry.md)
requires a reduction greater than 0.05 and three chain errors, with agreement
across starts. Each row gets one step with the same data, fixed order
polynomial, ramp and orbitals. The changes are separate. The [fit](training.json)
selected regularization using four chain folds. The mean forecasts of
improvement were 0.0037 for a refit of existing moves, −0.0065 for linear
order dependence and 0.0581 for a fourth round. Those are training estimates.

**Positive gains favor the new state.** The table reverses the sign of
the raw and adjusted changes in [paired.json](paired.json). Errors omit
one whole test chain at a time and recompute the normalization. The adjusted
column uses the [signed cross term](REPLAY.md) to reduce noise. It has
no role in deciding the result.

| Trial weights | Raw gain vs #431 | Ordered only | Uniform only | Raw gain vs refit | Adjusted gain vs #431 |
|---|---:|---:|---:|---:|---:|
| [Refit](control.npz) | 0.0146 ± 0.0111 | 0.0096 ± 0.0160 | 0.0199 ± 0.0158 | — | 0.0050 ± 0.0038 |
| [Order-dependent moves](order.npz) | 0.0047 ± 0.0026 | 0.0085 ± 0.0034 | 0.0007 ± 0.0038 | −0.0100 ± 0.0100 | 0.0023 ± 0.0017 |
| [Fourth round](fourth.npz) | 0.1125 ± 0.0420 | 0.1221 ± 0.0663 | 0.1031 ± 0.0537 | 0.0979 ± 0.0407 | 0.0957 ± 0.0193 |

- Park the single linear step on **global order** with this shrinkage.
  Even its gain plus three errors is below 0.013. Its fit chose the
  strongest penalty. Local order, nonlinear coefficients, multiple steps
  and other densities are open. The constant pull was held fixed.
- The fourth round is the one to revisit. At 2.68 chain errors its raw
  screen falls short. Both halves favor it (0.145 ± 0.065 and 0.080 ± 0.065).
  Omitting one chain shifts it by at most 0.0165. Relative signs agree
  everywhere and the effective weight fraction is 99.57%. The reweighted
  kinetic estimates differ by 3.49 ± 4.89. These checks cannot detect a
  region missed by every parent chain.
- On that arm the signed adjustment roughly halves the chain error, yet
  the [sensitivity check](sensitivity.json) gives tail indices of 2.81 raw
  and 2.20 adjusted. Blocking gives larger errors of 0.0471 and 0.0236.
  The adjusted refit has an especially low tail estimate of 1.92. Keep the
  adjustment diagnostic. Never count it as a second run.

The [fresh build](clean-build.txt), [parent probes](check-parent.json)
and [trial checks](variants.json) compare the compiled and packaged
implementations. All nine trial checks, including a squeezed pair in
each layout, agreed in sign and to within 7 × 10⁻⁹ µHa/e in total
local energy. The [replay guide](REPLAY.md) gives seeds, hashes, source
commits, commands and how to rebuild the summaries from the saved arrays.

## Fresh result on the frozen fourth round

The [prospective update](https://github.com/jjoshua2/open-problems/commit/3a0934fbc36ab0617740916faf6b84c4efb02031)
fixed the weights, seed, budget and comparison before sampling. We switched
the direction, drawing positions from the fourth-round state and evaluating
the original #431 checkpoint at the same positions. All **16,384** positions
are new. Gains in the [confirmation report](confirmation.json) use the same
positive convention as this table. The first screen contributes no samples
to the confirmation.

| Fresh subset | Raw gain ± chain SE | Signed diagnostic |
|---|---:|---:|
| All 64 chains | **0.1135 ± 0.0294** | 0.1343 ± 0.0170 |
| 32 ordered | 0.1061 ± 0.0393 | 0.1469 ± 0.0195 |
| 32 uniform | 0.1209 ± 0.0442 | 0.1216 ± 0.0281 |
| First 128 steps | 0.0953 ± 0.0475 | 0.1337 ± 0.0258 |
| Last 128 steps | 0.1316 ± 0.0378 | 0.1348 ± 0.0231 |

The raw reduction exceeds 0.05 and is 3.87 jackknife errors above zero.
This clears the research screen for this particular state. It does not
establish the size of the gain to three errors above 0.05. A separate
sensitivity check resampling whole chains within each start group gave
a 95% percentile interval of 0.0565 to 0.1709. The raw influence series
had R-hat 1.0061, a tail estimate of 2.52 and blocking error 0.0278.
The reweighting fraction was 99.54%, with zero sampled sign changes.
A high fraction cannot rule out missing modes or unsampled node crossings.

**The largest observation matters, but does not explain the gain.**
At step 58, chain 40 (zero-based), the fourth-round and original local
energies were −8,221.79 and −8,197.54. Independent [JAX checks](extremes.json)
at this position and the two ends of the first interval's log-ratio range
agreed to within 6 × 10⁻⁹ µHa/e in both states. Dropping this position for
sensitivity reduces the raw gain by 0.0076, leaving 0.1059. Dropping its
whole chain changes the gain by −0.0067. Omitting any one chain moves it
by at most 0.0080. No observation was removed from the result.

**Absolute energy is a separate question.** Direct sampling of the fourth
round gave −9,441.955 ± 0.223 (nominal chain error). The two starts were
0.34 errors apart. The kinetic gap was 0.84 SE. The combined energy
R-hat was 1.0044 and log-amplitude R-hat 1.0176. The combined tail estimate
of 2.28, high-log group (3.1%) and mixing triggered warnings. The ordered
subset also warned on settling and both subsets on effective sample size.
Subtracting two independently sampled absolute means cannot resolve the
gain. The result above is a reweighted comparison with a matched parent.
The [upstream check](logpsi-check.json) agreed on all 128 saved positions
(maximum log-amplitude error 1.88 × 10⁻¹², zero phase gap). No second
full sampler, verifier pair or QMBL score is implied.

A [crowded-start diagnostic](crowded.json) using the code in
[verifier PR 28](https://github.com/jjoshua2/verifier/pull/28) dispersed
79 clusters. The other 49 finished at low amplitude, at most −146.8
in log units versus a low cutoff of −138.6. No high-density trap or
borderline case appeared on this seed. JAX agreed on signs and within
4 × 10⁻¹² in log amplitude on 16 final extremes. Both hosts per chain
came from the same run. These walks diagnose the state and add no
energy observations.

## What to do next

Use [fourth.npz](fourth.npz) with the exact [state.py](https://github.com/jjoshua2/open-problems/blob/b306f836d7622e4bc3d12b12e902d76e3b115b98/qmbl-gas-rounds/state.py).
Preserve its hash and the two-start check. Budget
two independent full samplers including the packaged kinetic checks before
considering a separate entry. Keep #431 and #434 frozen. The isolated extra
round includes both amplitude and displacement terms. A useful next physics
test would freeze the fit, set each group back to zero separately and
compare both ablations to the full fourth round on new positions. This
would identify which terms to transfer to rs 100. No claim about the
other densities, spin sectors or the cause of the earlier miss follows.

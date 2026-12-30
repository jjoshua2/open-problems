# Gas chains after warm-up

**Follow-up.** See the [independent BCC parent replication and FCC mixing tests](../gas-replica/README.md)
before repeating either study.

[Reproduction and equations](REPLAY.md) · [Prior pilots](../gas-order/README.md) · [Compiler checks](../gas-transfer/COMPILER.md)

[BCC 64](#bcc-64) cleared its screen with an unadjusted **+0.0836 ± 0.0244**
over the matched parent. Independent absolute energies remain too noisy
to establish a new record.

**FCC 136 has two problems.** Mixing plain proposals into warm-up prevented
the launch stalls seen in a matched test. Large effects on the energy
comparison also happened late, after successful launches. A longer
drift-only warm-up did not resolve them.

All energies are per electron in µHa. Positive gain means the trial is
lower than its parent. The error after ± is a nominal whole-chain or
matched-start error. Heavy tails and failed mixing checks limit what these
errors mean. These are solver diagnostics. No public entries or verifier
estimators changed.

## FCC 136

### Why four earlier chains stalled

The [earlier robust trial](../gas-order/README.md#fcc-136) looked better by
0.155, but one observation contributed 0.225 through its change in weight.
That was the first retained draw in chain 3. Its log magnitude was −378,
far below the later values near −140.

We [replayed](fcc/rejections.json) this chain and three others from the
[three archived launches](fcc/mixed.json). Each held its initial position
through all 200 drift proposals and ten more at the start of production.
Every one of the 840 proposed configurations had higher target density.
The reverse move was sufficiently unlikely that **all 840 correct
Metropolis–Hastings decisions were rejections**. Each chain accepted
proposal 211, the first symmetric proposal. The replay recovered the
first stored log magnitudes. These four selected histories explain the
mechanism. Use the independent test below to estimate its frequency.

### What fixed the launches

[128 new matched starts](fcc/mixed.json) on the parent at rs 30 used
the same 20 blocks and fixed widths. One arm made ten drift proposals
per block and the other made seven drift followed by three plain
proposals at one eighth the drift time step. Both kept the original
acceptance test and produced one observation after ten more drift and
ten plain proposals.

| Diagnostic | Drift only | Mixed |
|---|---:|---:|
| No movement at any warm-up block boundary | 17 | 0 |
| Log magnitude below −200 at move 200 | 18 | 0 |
| Still below −200 at the first draw | 18 | 0 |
| First energy more than 500 from the parent reference | 11 | 0 |
| First energy standard deviation across starts | 507.5 | 58.6 |

All 18 discordant starts favored the mixed recipe. The predeclared
two-sided matched test gave **p = 0.00000763**. All 11 large
first-energy deviations came from the 18 low starts. The roughly
75-fold difference in **first-draw variance** is descriptive. The two
banks have different transient means and cannot establish a stationary
variance reduction. Zero events in 128 starts cannot rule out rare stalls.

![Two FCC tests. Low-amplitude starts fall to zero after mixed warm-up. One common start contributes 10 and 7 large effects in separate drift arms.](fcc/launch.svg)

### Do extremes cluster early?

The [separate 24-start test](fcc/warm.json) forked each trajectory after
200 drift proposals. The longer arm received 400 additional drift
proposals. None of the 24 starts was below −200 at the fork. This tests
the broader timing question on apparently successful launches. It cannot
measure how long a specifically stalled chain would take to recover.

An extreme means the absolute influence of one sample on the estimated
gain exceeds 2.702, fixed on the [spent pilot](fcc/fcc-plan.json). The
second test counts parent energies more than 98.903 from the pilot mean.

| Statistic | First 8 draws | Last 24 draws | Early minus late, percentage points |
|---|---:|---:|---:|
| Paired influence after 200 | 11/192 | 26/576 | +1.22 ± 3.30 |
| Paired influence after 600 | 6/192 | 15/576 | +0.52 ± 1.40 |
| Parent energy after 200 | 7/192 | 24/576 | −0.52 ± 1.29 |
| Parent energy after 600 | 9/192 | 27/576 | 0.00 ± 1.88 |

**No clear early excess.** The primary contrast was 0.37 standard
errors. Six starts had higher early rates, nine had lower rates and
nine tied. Extending warm-up changed the early excess by only
0.69 ± 3.53 percentage points (short minus long). The largest absolute
influence in each arm occurred on draws **21 and 32**. Omitting the
corresponding chain for sensitivity reversed both estimates. All rows
remain in the results.

[Shared-start analysis](fcc/starts.json) found that start 12 (zero-based)
had the most extremes in both arms. Event counts correlated at 0.72
across arms. This fell to 0.18 when recomputing both sets without start 12.
The corresponding correlation for large parent-energy deviations was −0.01.
The signed trial-to-parent amplitude ratio had split R-hat 1.149 and 1.201,
despite effective weight counts of 767.0 and 767.7 out of 768.
Check mixing of the **ratio itself** before trusting the comparison.
These exploratory results do not identify a distinct physical phase.

### Variance of the energy comparison

The [controls](REPLAY.md#variance-controls) have zero expectation in
equilibrium. Coefficients and scales come only from the old pilot.
We kept all samples, with no clipping, restart or change to either
wavefunction. A correction cannot fix failure to reach equilibrium.

| Warm-up | Raw gain | Signed Hermiticity correction | Kinetic correction |
|---|---:|---:|---:|
| 200 drift | −0.040 ± 0.078 | −0.012 ± 0.071 | −0.030 ± 0.066 |
| 600 drift | +0.067 ± 0.096 | +0.050 ± 0.081 | +0.082 ± 0.111 |

The signed correction reduced estimated variance by **18% and 30%**.
Its paired shifts were +0.028 ± 0.014 and −0.016 ± 0.019. Both
descriptive variance-ratio intervals include one. Averaging the two
estimates with uncertainty grouped by common start gave only **1.01×**
efficiency after charging the pilot. The kinetic correction cut variance
by 28% in one arm and increased it by 34% in the other. The long arm
failed log-amplitude R-hat at 1.0504. The raw influence tail indices
were 1.59 and 1.55. Neither correction met the adoption criteria.

For the [absolute parent energy](fcc/absolute.json), the signed
correction multiplied estimated variance by 5.40 and 7.73. The direct
kinetic correction multiplied it by 1.66 and 1.80. **Keep the raw
absolute energy.** A correction useful for a small contrast need not
help either energy on its own.

### Independent mixed production

[32 new chains](fcc/production.json) with mixed warm-up had **zero**
starts below −200 at move 200 and at the first observation. None fell
below that level in 64 production cycles. The test measured both energies
on even cycles. The influence rate was higher in the first eight measured
draws by 3.78 ± 2.29 percentage points. Parent energy extremes differed
by 4.04 ± 1.93 points. These secondary results leave an early excess
possible. Neither reaches three errors. The spacing differs from the
24-start comparison.

**The next bottleneck is the trial-to-parent ratio.** Split R-hat went
from 1.234 at 32 cycles to 1.178 at 64. The ratio's estimated correlation
time was 13.1 cycles with only 122 bulk effective samples from 2,048.
The corresponding energy R-hat was 1.008 on the 1,024 scored positions.
The parent was 2.86 combined errors above the #465 reference and the raw
gain was **+0.0166 ± 0.0793**. The influence tail index was 1.58.
Omitting the most influential chain changed the sign.

The fixed signed control gave +0.0127 ± 0.0743, a **12%** reduction
in estimated variance with only 0.83× efficiency including the pilot.
The kinetic control increased it 2.29×. Direct-energy variance increased
under both adjustments. Use the mixed launch for this solver screen.
Keep the current wavefunction. Before spending more on paired energies,
run a longer log-only pilot to test ratio mixing across independent starts.
Score a fixed subset only after choosing a production schedule on the pilot.

[Matched launch log](../../log/2026-12-30-X-fcc136-mixedburn-Codex.md) ·
[Drift comparison](../../log/2026-12-30-X-fcc136-warm-Codex.md) ·
[Independent follow-up](../../log/2026-12-30-X-fcc136-mixedcheck-Codex.md)

## BCC 64

**The frozen joint refit passed the predeclared screen at rs 100.**
The [long run](bcc/long.json) used 16 lattice and 16 uniform starts,
each with 2,048 blocks. Both states were evaluated on every fourth
block. This yields 16,384 matched energy positions, with 65,536
measurements of lattice order. No old trajectories were pooled.

| Starts | Raw gain, µHa/e | With fixed signed correction | Adjusted variance / raw |
|---|---:|---:|---:|
| Lattice | +0.1059 ± 0.0323 | +0.0991 ± 0.0274 | 0.717 |
| Uniform | +0.0612 ± 0.0368 | +0.0685 ± 0.0204 | 0.306 |
| All | **+0.0836 ± 0.0244** | +0.0838 ± 0.0170 | 0.485 |

The raw gain exceeds the 0.03 floor and three times the larger of
the chain and blocking errors (0.0244 and 0.0234). The two start groups
differed by 0.91 combined errors. All four quarters favored the trial.
The second half exceeded the first by 0.0649 ± 0.0467. In a
[whole-chain sensitivity check](bcc/stability.json), recomputing after
each deletion gave gains from 0.0741 to 0.0914. The smallest ratio
to the recomputed chain error was 3.17. The earlier measurements were
[+0.0757, +0.0448](../gas-refit/README.md#bcc-64) and
[+0.0370](../gas-order/README.md#bcc-64). Keep their warnings and
decisions separate.

**Order fluctuates slowly after settling.** The order correlation time
was 8.47 blocks. Its split R-hat fell from 1.052 after 128 blocks
to 1.006 at 1,024 and 1.0036 at 2,048. Mean order was 0.15421
and 0.15443 for the two starts. The last quarter differed from the
first by −0.00017 ± 0.00095. Order accounted for 81% of variation
in chain-average log magnitude using the earlier frozen slope.
The amplitude ratio R-hat was 1.0020. Retain both starts and the full
warm-up. Check order separately from energy.

**A promising control for comparisons.** The fixed signed term moved
the gain by +0.00021 ± 0.01571. The estimated variance fell by 51.5%
(descriptive ratio interval 0.318–0.744). Charging 768 s of pilot time
against 3,082 s of fresh sampling and scoring gives about **1.65×**
efficiency. This is a statistical estimate on shared hardware. The
paired influence tail index was 2.41 raw and 2.16 adjusted. Several
alternative tail fits for the adjustment fell below two. Do not use
the smaller error for a record claim. On the [absolute energy](bcc/absolute.json)
the same kind of control saved only 1.8% before pilot cost. The kinetic
correction increased its variance by 40%.

**Why this is a lead.** The joint state measured −7,696.3858 ± 0.0667
directly and the matched parent measured −7,696.3022 ± 0.0741.
Comparing the direct result with the separate
[#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
estimate of −7,696.383 ± 0.063 gives only +0.0028 ± 0.0917.
The separate measurement cannot
resolve the gain. Keep #457 unchanged. The next discriminating test is a
fresh, fixed-budget **parent-density** comparison with the same
[joint weights](../gas-refit/bcc/joint.npz), both starts, unadjusted
primary gain and an independent tail check. Use the earlier
[precision plan](../gas-order/README.md#bcc-64) for a target error of 0.01.

[Attempt log](../../log/2026-12-30-X-bcc64-long100-Codex.md) ·
[Controls](bcc/bcc-plan.json) · [Maximum-impact checks](bcc/stress.json)

# Independent BCC replication and FCC mixing

**Follow-up.** The [direct BCC and paired FCC measurements](../gas-energy/README.md) supersede the next-run suggestions below. Both states remain candidates.

[Reproduce the tests](REPLAY.md) · [Previous warm-up work](../gas-warm/README.md) · [Entry warnings](#corrections-to-other-fcc-comparisons)

- [BCC 64](#bcc-64) gained **0.07050 ± 0.01839 µHa/e** in an independent paired test on the parent. The absolute lead over #457 remains open.
- [FCC 136](#fcc-136) gained **2.03×** effective ratio samples per second from spin swaps in the short pilot. A [longer run](#long-confirmation-from-opposite-spin-patterns) reached ratio R-hat **1.0027** from opposing spin starts.

![Two gas diagnostics. BCC gains remain positive on either density. In the two shorter FCC pilots, split R-hat stays above 1.01 through 320 cycles.](checks.png)

The figure covers the matched comparisons. The separate long confirmation
uses eight new starts. All estimates are solver diagnostics. No public
entry or verifier protocol changed.

## BCC 64

**The gain replicated from the original parent.** At rs 100 the frozen
joint motion and amplitude fit lowered the matched energy by
**0.07050 ± 0.01839 µHa/e** (3.83 nominal standard errors).
The result passed all seven [predeclared checks](../../claims/X-bcc64-parent100.md).
Keep the joint checkpoint for direct scoring. Leave
[#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
unchanged.

[New report](bcc/parent.json) · [Previous joint-density experiment](../gas-warm/bcc/long.json)
· [Parent and trial hashes](REPLAY.md#sample-again)

Both seeds sampled only the original parent. We evaluated the parent
directly and the frozen joint trial by normalized reweighting on each
position. The earlier joint-density observations are **excluded**.
Each seed used 16 jittered lattice starts and 16 uniform starts. Uniform
starts first received 1,400 plain proposals. All chains then received
500 drift and 250 plain proposals in 50 groups. We froze the resulting
width per bank. Over 2,048 further blocks of four drift plus four plain
proposals per chain, we tracked order and log magnitude at every block
and both energies on every fourth block. No early stopping or retraining.

| Comparison | Paired draws | Parent minus trial, µHa/e |
|---|---:|---:|
| Earlier, sampled on the joint state | 16,384 | +0.08361 ± 0.02441 |
| **New, sampled on the parent** | **32,768** | **+0.07050 ± 0.01839** |
| Seed 1006431 | 16,384 | +0.04094 ± 0.02344 |
| Seed 1006432 | 16,384 | +0.10005 ± 0.02771 |
| Lattice starts | 16,384 | +0.06795 ± 0.02854 |
| Uniform starts | 16,384 | +0.07306 ± 0.02367 |
| First half | 16,384 | +0.07779 ± 0.02199 |
| Second half | 16,384 | +0.06330 ± 0.02517 |

Each pair of subsets partitions the new data differently. The sign
replicated in both seeds, though seed 1006431 alone would miss the
three-error gate. The difference from the previous estimate is −0.01311 ±
0.03056. The primary threshold was the larger of 0.03 and three times
the larger of the chain jackknife and blocking errors (0.01839, 0.01573).
That gives 0.05518. Removing each chain in turn gave 0.06359–0.07582,
with a minimum of 3.65 recomputed errors.

**Diagnostics.** Split R-hat was 1.0030 for lattice order and 1.0024 for
the signed ratio. Order correlation time was 8.10 blocks, longer than
the four-block energy stride. Whole-chain errors account for dependence.
Signed overlap was 0.99816, with zero relative sign changes and an
effective weight count of 32,340. That count measures concentration only.
Both kinetic discrepancies were under 0.23 errors overall. The parent
has a tail warning (Hill 2.95), also present for seed 1006431 and the
lattice subset. Raw paired influence had Hill estimates 2.51–2.70 across
five cutoffs. [Independent x64 checks](bcc/stress.json) at extremes of
raw influence, corrected influence and order agreed in sign and within
9.4e−9 µHa/e for total energy.

**What still needs a direct comparison.** The direct parent was
−7696.2772 ± 0.0633, 1.18 combined errors from #457 at −7696.383 ±
0.063. The reweighted trial was −7696.3477 ± 0.0550. This is 16.05
below the listed −7680.3 ± 0.2, yet 0.0353 above #457's older point
estimate. The earlier direct joint measurement was −7696.3858 ±
0.0667. The absolute measurements do not establish a new best over #457.
A 0.0705 gain cannot reach two independent errors against a reference
with 0.063 uncertainty even with negligible trial error. A stronger
absolute comparison needs **both** uncertainties reduced. At equal
precision, each would need to be below 0.0249 µHa/e if this gain holds.

**Variance reduction.** The [fixed signed correction](bcc/parent-plan.json)
gave +0.06605 ± 0.01385 and shifted the raw result by −0.00445 ±
0.00770. Estimated variance fell 43%, with a descriptive variance ratio
interval of 0.45–0.70. Charging the entire 2,310 s old pilot and its other
scoring passes against this one 2,091 s production run gives just 0.84×
efficiency. Adjusted Hill estimates reach 1.86 at the smallest cutoff.
Use raw gain for the decision. Keep the correction diagnostic.

## FCC 136

Use this evidence for choosing a **solver sampler** at rs 30. These tests
measured logs and signs on the original [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
parent and the [frozen robust trial](../gas-order/fcc/robust.npz). No trial
energy was selected. Every sign change and low-probability proposal is
handled by the same acceptance rule. Every observation is retained.

### Spin swaps

In the [first test](fcc/ratio.json), seed 1363061 produced 24 new
[successful mixed launches](../gas-warm/README.md#what-fixed-the-launches).
Each start forked into two independent streams after 200 warm-up moves
and a shared 20-move cycle. Each arm made another 160 cycles with ten
drift proposals and ten other proposals. We alternated the execution
order and included mutation and both amplitude calls in the clock.

| Last ten proposals | Seconds | Bulk ESS | Tail ESS | Ratio R-hat | Spin R-hat |
|---|---:|---:|---:|---:|---:|
| Ten plain | 371.99 | 269 | 1,203 | 1.0654 | 1.0535 |
| Two plain, eight swaps | 370.50 | 545 | 2,021 | 1.0362 | 1.0348 |

Choose one up and one down label uniformly and exchange their coordinates
at fixed spin counts. This proposal undoes itself with the same probability.
The [acceptance test](exchange.py) compares log U to twice the change
in the parent's log magnitude. **5,587 of 30,720 swaps** were accepted
(18.2%). Replaying the recorded log comparisons recovered every decision.

Bulk effective samples per second improved **2.03×**, tail throughput
**1.69×**. Charging half the shared 29.64 s launch to each arm also gives
2.03× bulk. Omitting one matched start at a time gave 1.33–2.58×.
[Paired bootstrap](fcc/ratio-sensitivity.json) percentiles at fixed times
span 1.06–4.85×. The point estimate passes the 1.5× gate, with substantial
uncertainty about its size. The paired mean ratio shift was +0.00155 ±
0.00077 and the parent log shift +0.242 ± 0.174, within three start errors.

**Mixing remains incomplete.** The two half-run ratio R-hats with swaps
were 1.063 and 1.059. The control's only relative sign change came on
cycle 123. The swap arm's largest excursion came on cycle 129. The
[packaged check](fcc/stress.json) reproduced signs on both extreme rows
and both sides of an acceptance and rejection, with a maximum log-ratio
error of 1.95e−9.

[Short-range spin order](fcc/spin.json) helps explain where to look next.
Count distinct opposite-spin pairs minus same-spin pairs at periodic
distance below 2 rs. Across starts, mean D correlated with mean signed
ratio at 0.70 in both arms. Within-chain correlations were 0.19 and
0.39. The D shift with swaps was +1.90 ± 0.94. Its first-to-last-half
change was +0.09 ± 1.40 with swaps and −2.14 ± 1.62 without.
This secondary analysis cannot show that D is the only slow variable.

### Momentum-driven moves

The [second experiment](fcc/trajectory.json) used seed 1363062, 16 new
paired mixed starts and 320 cycles per arm. Both arms kept two plain moves
and eight swaps. One replaced the ten drift proposals with one Hamiltonian
Monte Carlo (HMC) trajectory of ten leapfrog steps. The force is twice the
gradient of the parent log magnitude in physical units. Each trajectory
refreshes Gaussian momenta, randomizes the step by ±10%, flips the final
momentum and accepts using the full change in log density and kinetic energy.

We set the nominal step to 1.8 on 48 spent positions from the first
experiment using expected accepted squared displacement with an acceptance
floor of 40%. The largest discrepancy when reversing four trajectories
was 4.04e−9. The [packaged log-ratio check](fcc/trajectory-stress.json)
agreed within 2e−11. The common launch cost 20.76 s. Calibration cost 13.27 s.

| Motion before plain moves and swaps | Seconds | Bulk ESS | Tail ESS | Ratio R-hat | Spin R-hat |
|---|---:|---:|---:|---:|---:|
| Ten drift proposals | 468.07 | 927 | 2,222 | 1.01583 | 1.01421 |
| One HMC trajectory | 475.17 | 1,057 | 1,936 | 1.01578 | 1.00979 |

The ratio shift was −0.00037 ± 0.00040. Log and D shifts were within
half a start error. HMC accepted 3,659 of 5,120 trajectories. **Keep
drift plus swaps.** Bulk throughput improved just 1.12×, or 1.09× charging
launch and calibration. Tail throughput fell to 0.86×. All paired deletions
missed 1.5×. [Bootstrap percentiles](fcc/trajectory-sensitivity.json)
were 0.83–1.72× for bulk and 0.49–1.51× for tail. Neither arm cleared
1.01 for the ratio, even though both did for parent log magnitude.
These results apply to this trajectory length and calibration.

### Long confirmation from opposite spin patterns

**The [long test](fcc/long.json) passed all the mixing checks set in
advance.** Seed 1363063 used eight independent new starts. After mixed
launch, [initialization](long_swap.py) deliberately pushed four chains
to high D (+96 to +129) and four to low D (−262 to −248). This manipulation
ended before burn-in. Use the following exact schedule for a solver
replication on this state.

1. Launch with 20 groups of seven drift and three plain proposals at the
   [fixed widths](fcc/long-launch.npz), then ten drift and ten plain.
2. For a stress test only, make the 512 attempted relabelings per start
   to separate the spin patterns. Save the permutation and both D values.
3. Run 128 additional burn cycles. Each cycle uses ten drift proposals,
   two plain at one eighth the drift time step, and eight uniform
   opposite-spin exchanges with full Metropolis correction.
4. Keep all 2,048 further cycles per chain with exactly the same schedule.
   Check ratio, parent log and D in each half separately. Also compare
   means between the two start groups. Record every warning.

| Observable | Full split R-hat | First half | Second half | High minus low, chain SE |
|---|---:|---:|---:|---:|
| Signed ratio | 1.0027 | 1.0046 | 1.0056 | −0.000276 ± 0.000271 |
| Parent log magnitude | 1.0010 | 1.0015 | 1.0016 | +0.026 ± 0.161 |
| D | 1.0021 | 1.0043 | 1.0067 | −0.536 ± 0.439 |

The 16,384 production draws gave **2,991 bulk and 6,534 tail effective
ratio samples**. Swaps accepted 18.48%. No production logs fell below
−200 and there were no relative sign changes. The [packaged check](fcc/long-stress.json)
matched the largest ratio excursion in each group within 5.1e−12 in
log ratio. Every leave-one-chain ratio R-hat was below 1.0031.

The ratio still had R-hat 1.0345 at cycle 128 and 1.0179 at 256.
It reached 1.0088 by 512 on this run. These prefixes are retrospective,
so do not use them as an early stop. The high and low groups each have
only four chains. **Use the recipe for the next independent energy test.**
Check the energy, signed influence, both kinetic paths and tails separately
on more independent starts. This experiment has no local energy samples.
The short matched test establishes the throughput benefit of swaps. The
long experiment also added burn and production time, so its convergence
cannot be attributed to swaps alone.

## Corrections to other FCC comparisons

The [six-row audit](../../log/2026-12-30-X-fcc-spin-evidence-Codex.md)
links Claude's later spin checks to the original entries. For #550, #564,
#565, #576, #577 and #626, the raw quote remains visible but the margin
is unreliable. Use #496 and #613 for the two cells with lower open plain
alternatives. At 274 electrons and rs 40, read the [recent plain pair](../../log/2026-12-24-X-q15-checks-232-274-CLAUDE.md)
before comparing with #576. Both plain runs have warnings.
Do not transfer a failure to a different spin sector or density.

## Other work

- [113-electron crystal](../heg113/MEASUREMENT.md) tracks validation and the independent queue.
- [184-electron pair](../trained-gas/README.md#production-status) tracks both completed accelerated runs, timing and warnings.
- [Memory check on verifier #31](../../log/2026-12-30-X-heg184-closing-memory-Codex.md) covers the large and odd-shaped closing log calls only.

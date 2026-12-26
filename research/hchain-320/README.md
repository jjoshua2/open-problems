# H102 at one bohr with 320 spin multiplets

The [P320 archive](SHA256SUMS) lowers the energy by **0.158616 µHa per atom** relative to [P256](../hchain-256/README.md). It gives **−34.77407629430035 Ha total** or **−0.34092231661079 Ha per atom** for the open STO-6G chain with 102 electrons. These are normalized contractions of saved singlets, including nuclear repulsion. They are research estimates from finite sweeps and approximate Hamiltonians. They give no exact ground energy or paired leaderboard score.

**If peak rank can rise, [G320](ALLOCATION.md) does better.** Scaling up the allocation learned at 200 and continuing from P320 gives **−34.77407915202427 Ha** or **−0.34092234462769 Ha per atom**. That gains 0.028017 µHa per atom over P320 and 0.186633 over P256 while using 1.49% fewer projected coefficients than P320. G320 reaches **375** on its busiest bond. For a strict 320 ceiling, see the separate P320 and compression results.

**[Follow-up across lengths and spacings](../hchain-profile-transfer/README.md).** The lowest one-bohr result is now −34.774079368490 Ha for a length-based allocation followed by a tight sweep. It gains 0.030139 µHa per atom over P320 with 1.50% fewer projected coefficients at a peak of 379. Polishing G320 gives a gain of 0.029707 at peak 375. The matching flat continuation finishes just above P320. The length-based rule also beats flat allocation on three comparisons at the 200 scale.

[Replay](REPLAY.md) · [Archive parts](PARTS.sha) · [Fixed-budget results](energies.csv) · [Allocation experiments](ALLOCATION.md) · [Signed checks](EXACT.md)

| Saved state | Total energy (Ha) | Gain over P256 (µHa/atom) |
|---|---:|---:|
| P200 | −34.774008152095 | −0.509445 |
| P256 | −34.774060115449 | 0 |
| L320 after growth | −34.774076010865 | 0.155837 |
| P320 after one tight sweep | −34.774076294300 | 0.158616 |

The P320 gain relative to the earlier [K121 solver estimate](../hchain-102-multiplets/README.md) is 5.243101 µHa per atom, and relative to its D90 compression it is 15.539434. Those comparisons rely on old logs. The recent P states share an operator and have reloadable tensors.

## What the extra budget bought

The [three two-site sweeps](logs/grow.log) started from P256 at zero noise and a 1e−9 MPO cutoff. The last change was +2.64 × 10⁻⁸ Ha with reported discarded weight 3.12 × 10⁻⁸. The [L320 contraction](logs/contract.log) uses the cached 1e−17 MPO. Replacing its energy with the final loose training energy would shift the result by 7.85 µHa per atom, far more than the whole improvement. [The single-site sweep](logs/polish.log) added 0.002779 µHa per atom on this operator. All tables use the stored-state expectations.

P320 uses 13,117,154 projected coefficients, 57.6% above P256. The gain per added million coefficients fell from about 0.163 µHa per atom for P200 → P256 to 0.033 for P256 → P320. The [adaptive comparisons](ALLOCATION.md) look for less costly ways to keep the gain. Training a larger source incurs its own cost.

## Does the gain survive tighter cutoffs?

Changing the integral threshold from 1e−13 to 1e−14 and the MPO cutoff from 1e−17 to 1e−18 lowers each of the three fixed-state estimates by about 0.0000354 µHa per atom. The P256 → P320 and P320 → G320 **differences each change by less than 0.00000002 µHa per atom**. See [the rebuilt operator and both P states](logs/precision.log) and [the G state](transfer/precisionG.log). The first attempt to rebuild the 6,327,198-term operator ran out of memory during simultaneous checks and exited with code 137. The retry with fewer concurrent jobs completed. This sensitivity check shares the basis, electronic integrals and contraction code. It gives no general error bar on the physics or convergence in rank.

## Forecast with no new fitted parameters

The [prospective test](https://github.com/jjoshua2/open-problems/blob/bf1099267a2276c59b68ba96e9cbdcd2c837ca6c/research/hchain-320/PLAN.md) concerns **L256 → L320** before either final single-site sweep. The observed gain was **0.163411 µHa per atom**. Both forecasts used the original exponent 2.99757734. For the recent scale, multiply the L200 → L256 gain by the ratio of the decreases of D⁻ᵖ over the two intervals.

| Forecast | Predicted gain (µHa/atom) | Absolute error |
|---|---:|---:|
| Original historical scale | 0.345406 | 0.181995 |
| Reset scale from L200 → L256 | 0.233578 | 0.070167 |
| Zero gain | 0 | 0.163411 |

The recent scale was closer for a second one-bohr interval. Both positive forecasts overshot again. The original scale did worse than predicting no change here. The [1.4-bohr check](../hchain-transfer-14/README.md) at smaller ranks also argues against assuming one correction works everywhere. These are nested calculations on a fixed system. The extrapolations give neither independent validation nor a bound on the remaining error.

## Checks on the archive

- Joining [part 0](P320.tar.xz.part0), [part 1](P320.tar.xz.part1) and [part 2](P320.tar.xz.part2) reconstructs the archive. A [fresh process](logs/reload.log) reproduces its energy within 2 × 10⁻¹⁴ Ha. The [spin projection](spin320.json) gives squared norm within 2 × 10⁻¹⁴ of one, |⟨S²⟩| below 3 × 10⁻¹⁵ and a maximum of 766 projected states. [Squared overlap](overlap320.csv) with P256 is 0.9999938868.
- [4,096 direct draws](draw320.json) were distinct, balanced and matched reverse contraction probabilities to relative error below 1 × 10⁻¹³. The [JAX export](EXACT.md) passed 3,077 signed checks per checkpoint on P200, P256 and P320. These check amplitudes and sampling, with no sampled local energies.
- [Structural paths](reach320.txt) exist on 3.118% of balanced strings. Even allowing one same-spin hop reaches at most 20.5863%. Cancellations can only reduce that support. The [scorer issues](../hchain-p200-support/SCORER.md) remain, including starting away from support and the cost of the independent estimator. No submission or scorer was changed.
- The additional G320 archive ([part 0](G320.tar.xz.part0), [part 1](G320.tar.xz.part1), [part 2](G320.tar.xz.part2)) [reloaded](transfer/reloadG.log) within 4 × 10⁻¹⁴ Ha. [Its spin check](transfer/spinG.json) gives 904 projected states and |⟨S²⟩| below 2 × 10⁻¹⁵. The [sampler](transfer/drawG.json) passed the same 4,096 checks. Its largest projected block grew from width 99 to 111 despite the smaller overall count. [Structural support](transfer/reachG.txt) fell slightly to 3.015%. The [signed tests](auditG.json) passed again.

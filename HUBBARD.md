# Hubbard: where we stand and what to try next

Brought up to date on 2026-12-28: the overview, the tables and the ranked ideas cover every log and entry up to that day. The published papers were checked on 2026-12-23. Finished and open items are in [BACKLOG.md](BACKLOG.md), and live work is in [claims/](claims/).

Everything here is the square-lattice Hubbard model with t = 1, U = 8, no t' and periodic boundaries, unless a line says otherwise. Energies are per site. **"Our estimate"** marks inference, not a measurement.

## Full 6×32 verification and a cheaper energy correction, 26 December 2026

**The raw 1, √2, 1 triple is under [full research verification](research/hubbard-response-edges/triple-pair/README.md).** Two attempts stopped in warm-up. The third uses the original seeds and the same 131,072 samples per sampler. At 18:58 UTC the first sampler had finished 256 warm-up sweeps per chain and 2,048 retained samples. The first local-energy check passed. Both full scorecards remain pending. Neither entry has changed.

[An intermediate-cost correction](research/hubbard-response-edges/ACTIONS.md) uses the hopping sum of the bare state while retaining the full response in the parent. Six coefficients fitted once on the first 6×16 group transferred to the other two groups. All gains below are matched estimates in t/site on the existing bridge draws, with one chain jackknife SE. The full mixed step below remains the stronger trial.

| Parent | Gain over raw | Gain over the earlier ratio |
|---|---:|---:|
| 6×16 eight, repeat | .000117(16) | .000103(15) |
| 6×32 weighted triple | .000112(11) | .000097(11) |

On 40 rows per cell the [prototype](research/hubbard-response-edges/bare_candidate.log) took about half the process CPU time of the mixed-step amplitude. It still visits every legal hop. Adding the two corrections showed no clear extra gain. The sign-changing direction, smooth cutoff and control variates also missed their tests.

**A more promising step near cancellation.** In [three archived comparisons](research/hubbard-response-edges/ENVELOPE.md), using half the sum of the absolute parent and the sum of absolute components to limit the step added 98 ± 35, 109 ± 59 and 19 ± 9 millionths per site over mixed. Restoring the old signs preserved most of the gain. Both transfer groups missed the three-SE target. The [fresh comparison](research/hubbard-response-edges/ENVELOPE_RESULTS.md) uses 40 independent chains per cell and keeps the same rule and estimator. Only 6×16 passed the incremental three-SE test. Both cells had to pass.

| New step, fresh samples | Gain over sampled PR parent | Extra gain over mixed | Energy per site |
|---|---:|---:|---:|
| 6×16 eight | .000705(97) | .000126(38) | −.760483(241) |
| 6×32 weighted triple | .000949(75) | .000032(12) | −.759428(189) |

The gain columns use paired samples. The 6×32 reference shifted .000616(267) between halves. Treat the absolute values cautiously. These corrected states have no full verification. [Independent replay](research/hubbard-response-edges/envelope_verify.py) agreed on all 288 checked values.

[Paying for the correction only at strong cancellations](research/hubbard-response-edges/SPARSE.md) failed the two-cell test. On 6×32 the shortcut activated for 1.06% of hopping neighbors and gave −1 ± 9 millionths of t/site against the uncorrected triple.

## Comparing stripe positions on identical samples, 26 December 2026

**Keep the 6×32 weighted triple as the first practical candidate.** On [9,600 new draws](research/hubbard-response-edges/BRIDGE.md), matched comparisons favored three positions over #287’s one by .000217(28) per site. Eight gained another .000053(39) over three, short of the three-SE test. On 6×16 all eight beat four even positions by .000055(4). The earlier direct result below uses different draws.

| Research trial | Matched reference | Paired gain per site |
|---|---|---:|
| 6×16 mixed step, eight positions | #225 eight | .000531(68) first, .000511(88) repeat |
| 6×32 mixed step, three positions | #287 one | .000837(76) |
| 6×32 mixed step, eight positions | #287 one | .000858(93) |

The reference means moved relative to the reported PRs. The [first 6×16 discrepancy and planned repeat](research/hubbard-response-edges/BRIDGE_REPEAT.md) are both retained. The stronger response ratio failed to transfer and the local motif fit was inconclusive. [Skipping small components inside the step](research/hubbard-response-edges/select_step.csv) saved 54% of process CPU time on 80 rows of the eight-position 6×32 trial. The full triple was still faster. [Lower-memory builds and isolated checks](research/hubbard-response-edges/BRIDGE_REPLAY.md) passed. Full verifier pairs remain pending. The measured workload projections exceeded this machine’s default score budget.

## Direct 1/8-hole tests, 26 December 2026

**6×32 cleared the research threshold.** The [three-position trial](research/hubbard-response-edges/DIRECT.md) uses the #287 checkpoint with translated amplitudes weighted 1, √2, 1. Sampling the signed sum directly gave **−.759009(94)** per site, below #287's reported −.758635(20) by **.000374(96)**, or **3.90 combined SE**. Every leave-one-chain comparison exceeded 3.7 SE. Prioritize the [unfiltered build](research/hubbard-response-edges/pack_windows.py) for a full pair. The earlier incomplete two-position measurement is separate. No verified entry changed.

**6×16 and 6×32 share a useful correction.** Positive numbers below are paired gains in t/site, with one delete-a-chain SE in parentheses. The first row was specified before the draws. Subsequent fits used older samples. On 6×32 these gains are relative to the triple.

| Multiplier | 6×16 on #225 | 6×32 on triple |
|---|---:|---:|
| .06 bounded step | .000415(25) | .000431(23) |
| [Shared fitted step](research/hubbard-response-edges/step_test.csv) | **.000570(51)** | **.000561(48)** |
| [Response ratio](research/hubbard-response-edges/inverse_check.csv) | .0000127(35) | .0000138(15) |

The fitted step is expensive and the 6×16 absolute result is only 1.85 combined SE below #225. The [response-ratio hosts](research/hubbard-response-edges/pack_inverse.py) use quantities already computed per determinant. On a separate #287 single-position transfer the ratio gained .0000115(42), short of three SE. [Replay and checks](research/hubbard-response-edges/DIRECT_REPLAY.md) include isolated verifier amplitude checks. Rebuild any older study library because of a [one-row energy bug](research/hubbard-response-edges/CACHE.md). All 83,328 archived components audited here matched after the fix.

**Small controls.** Across [160 new cases](research/hubbard-response-edges/BLOCKS.md) the earlier two-step spin scan averaged .005888 error/site. Keeping all tied starts at each spin and splitting by doublon count reduced that to .002486 at two hops and .000864 at three. The [integer counterexample](research/hubbard-response-edges/RIVAL.md) explains why a zero-residual winner can still lose. On a periodic 4×3 cell at U = 6 and t′ = −.35, deepen the spin-2 challenger even though spin 3 already has zero residual.

## What the starting orbitals can rule out

On the 3×3 torus with 2+2 electrons the lowest spin changes at U/t ≈ 3.742697469. For U = 8, using the odd combination of two tied products cuts the eight-step error from 0.02627 to 0.0000006104 per site. More iterations from the even start cannot close the last 0.00432584. See the [proof](research/hubbard-shell-sectors/PROOF.md), [165 small cases](research/hubbard-shell-sectors/README.md) and [implementation](research/hubbard-shell-sectors/NEXT.md). The 6×16 and 6×32 trained orbitals mix all eight free-shell spin modes. The free degeneracy alone gives no spin assignment for those states.

The largest forecasting miss revealed a second example. On a periodic 4×3 cell with six electrons and diagonal hopping t′ = −.3, [integer and rational checks](research/hubbard-response-edges/CROSSINGS.md) establish the complete ground-spin sequence **0 → 2 → 3** for repulsive U. Both crossings, near 4.805788 and 11.514947, are enclosed to a width of 10⁻¹⁴. The original closed shell cannot reach either higher-spin winner. This is a finite-cell result.

The [zero-residual selection error](research/hubbard-response-edges/RIVAL.md) on the same torus at t′ = −.35 led to a [second complete sequence and a continuous saturation curve](research/hubbard-response-edges/SATURATION.md). At −.35 the two crossings are near 3.070824 and 6.064296. For every −.35 ≤ t′ ≤ −.30, a rational formula brackets saturation to width 10⁻¹⁴ in U. At U = 8 spin 3 gives way to spin 2 at t′ ≈ −.327822043593 as t′ increases. [Query the curve](research/hubbard-response-edges/sat_uniform.py) using only Python and the [coefficient table](research/hubbard-response-edges/sat_functions.csv). The occupancy is six electrons on 12 sites throughout.

The [first transition is now enclosed too](research/hubbard-response-edges/FIRST_CURVE.md), to width 2 × 10⁻¹⁵ in U for that entire hopping interval. The sequence is always 0 → 2 → 3. At U = 6 the spin is always 2. Use [the two-curve query](research/hubbard-response-edges/first_phase.py) to test any point in the interval. This proof is for the six-electron torus only.

[The intervening spin-2 interval widens strictly](research/hubbard-response-edges/SPIN_WIDTH.md) as t′ increases on this torus. Its width in U grows by more than .348 for any .01 increase in t′ in that range. The first threshold is strictly convex as well.

Across [273 small controls](research/hubbard-response-edges/SPIN_SCAN.md), trying other total spins improved the two-step single-product start on 136, cutting mean error from .03770 to .00915 per site. On the 36 earlier tied test cases the full shell still won 24 times and the full-shell two-hop basis won all 36. Eighteen matches have an analytic explanation for four electrons with both boundaries antiperiodic.

## Earlier orbit screens on the live 1/8-hole states

[Longer warm-up checks](research/hubbard-response-edges/LONGER.md) and [raw data](research/hubbard-response-edges/longer.csv) use the same frozen checkpoints. Positive gains below are in t per site against the applicable submitted state on the same samples. Parentheses indicate one chain jackknife standard error. The two run lengths also use different seeds.

| Trial | Baseline | 130 sweeps | 256 sweeps |
|---|---|---:|---:|
| 6×16, eight positions with a = .06 | #225, eight | .000461(53) | **.000399(61)** |
| 6×16, four even with a = .06 | #225 | .000410(49) | .000359(59) |
| 6×32, two adjacent, no filter | #287, single | .000216(50) | .000203(39) |
| 6×32, three weighted, no filter | #287 | .000313(73) | **.000285(61)** |
| 6×32, two adjacent with a = .06 | #287 | .000531(68) | .000726(71) |
| 6×32, all eight with a = .06 | #287 | .000788(125) | **.000907(172)** |

**Practical 6×32 lead.** Use [three consecutive positions](research/hubbard-response-edges/pack_windows.py) weighted **1, √2, 1** if the scoring budget allows. The extra gain over [two](research/hubbard-response-edges/GROUPED.md) was .000097(23) and .000082(23). The [three-action research estimator](research/hubbard-response-edges/SUBSET.md) cut component energy calls from 5,120 to 1,920 on the longer run. It applies to linear sums only.

**Bounded step.** Apply the [bounded correction](research/hubbard-response-edges/JOINT.md) to the entire signed sum, with width 1.5. On 6×16, a = .12 gained .000689(146) on the first fresh run but .000407(224) on the longer run. Prioritize .06. The [one-hop estimator](research/hubbard-response-edges/THEORY.md) makes screening affordable. Direct evaluation is expensive. [Alternative estimators](research/hubbard-response-edges/EDGE_CONTROL.md), [negative results](research/hubbard-response-edges/README.md) and [partial verifier evidence](research/hubbard-response-edges/pair-evidence/README.md) are separate. At 8,192 of 131,072 first-sampler draws, the unfiltered adjacent pair gave −.758790(109) per site, about 1.4 combined standard errors below #287. Keep the submitted energies below.

**Estimating errors on solved controls.** In 108 new cases the [frozen forecast](research/hubbard-response-edges/GAP.md) using the initial energy split within the tied shell was within a factor of two 96 times, compared with 68 for the previous gap model. A [retrospective check against better variational competitors](research/hubbard-response-edges/ERROR_FLOOR.md) raised that to 100 and reduced the worst underestimate across 192 evaluation cases from 5.11× to 1.76×. The fit applies to a single-product solver after two Krylov steps. Do not use it to correct entry energies.

## The short version

- **Two steps won almost every cell.** First, propagator backflow: one determinant with the stripe's moments in the spin plane, whose local tables are learned on 6x16 and carried to larger cells. Second, the [two-body response](library/formulas/two-body-response-on-determinant.md) on top of it, worth 0.002 to 0.010 per site. We have 62 open entries, on 58 cells.
- **Carry, don't retrain.** The response fitted on 6x16 moves to wider cells with one fitted number ([log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md)), and the tables move to a new U by a straight line: 97% of the trained gain at U = 6 and 99.7% at U = 12, but only 82% at U = 20 ([log](log/2026-12-24-X-hubbard-terms-and-u-rule-CLAUDE.md)).
- **Match the order to the coupling.** At 1/6 holes and U = 4 or 2 the stripe is the wrong order: a state without stripes is lower ([log](log/2026-12-24-X-hubbard-12x12-sixth-holes-low-u-CLAUDE.md)). At U = 6 both are level before the response, and the state without stripes is lower with it. Always compare after the response.
- **d-wave pairs add little:** 0.0003 on 6x16 and 0.0005 on 6x12 for the stripe ([log](log/2026-12-24-X-hubbard-pairing-term-CLAUDE.md)). They help on 8x8 and in half-filled stripes with t' = -0.2.
- **Distinguish a lower energy from affordable scoring.** The eight-position sum in #225 gained 0.000698 per site. Older diagonal and Lanczos tests were inconclusive, unsuccessful or too costly to score. Averaging over lattice shifts gains up to 0.002 on 8x8 and fades with size ([log](log/2026-12-24-X-hubbard-lattice-averaging-CLAUDE.md)).
- **Weakest evidence: U = 12.** Three of those 20 entries have two full verifier runs ([#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197), [#377](https://github.com/quantum-many-body-leaderboard/open-problems/pull/377), [#384](https://github.com/quantum-many-body-leaderboard/open-problems/pull/384)). The other 17 rest on our own sampling.

## Our states, cell by cell

### 1/8 holes, U = 8

| Cell | Electrons | To beat | Ours | Entry | Verifier runs by us | Log |
|---|---|---:|---:|---|---|---|
| 6x16, previous single stripe | 42+42 | -0.757810(28) | -0.759349(26) | superseded in #225 | patched pair, both samplers | [log](log/2026-12-23-N-04-CLAUDE.md) |
| 6x16, summed over stripe shifts | 42+42 | -0.757810(28) | **-0.760047(24)** | [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) | patched pair, both samplers | [log](log/2026-12-25-X-hubbard-stripe-shift-sum-CLAUDE.md) |
| 6x32, summed over three stripe positions | 84+84 | -0.7483 | **-0.758963(20)** | [#652](https://github.com/quantum-many-body-leaderboard/open-problems/pull/652) | patched pair, both samplers | [log](log/2026-12-29-X-hubbard-three-positions-CLAUDE.md) |
| 6x32 | 84+84 | -0.7483 | -0.758635(20) | [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) | patched pair, both samplers | [log](log/2026-12-24-X-hubbard-response-6x32-CLAUDE.md) |
| 6x48, summed over three stripe positions | 126+126 | -0.749102(38) | **-0.758477(17)** | [#692](https://github.com/quantum-many-body-leaderboard/open-problems/pull/692) | research pair, both samplers | [log](log/2026-12-29-X-hubbard-three-positions-CLAUDE.md) |
| 6x48 | 126+126 | -0.749102(38) | -0.758245(18) | [#399](https://github.com/quantum-many-body-leaderboard/open-problems/pull/399) | patched pair, both samplers | [log](log/2026-12-24-X-hubbard-response-6x48-CLAUDE.md) |
| 6x64 | 168+168 | -0.7482 | **-0.757965(22)** | [#517](https://github.com/quantum-many-body-leaderboard/open-problems/pull/517) | one patched run, first sampler | [log](log/2026-12-25-X-hubbard-response-6x64-CLAUDE.md) |
| 8x16 | 56+56 | -0.7568 | **-0.759058(37)** | [#313](https://github.com/quantum-many-body-leaderboard/open-problems/pull/313) | one full run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |
| 8x24 | 84+84 | -0.7546 | **-0.757417(76)** | [#314](https://github.com/quantum-many-body-leaderboard/open-problems/pull/314) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |
| 8x32 | 112+112 | -0.7547 | **-0.757675(56)** | [#315](https://github.com/quantum-many-body-leaderboard/open-problems/pull/315) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |
| 12x16 | 84+84 | -0.7562 | **-0.758165(67)** | [#427](https://github.com/quantum-many-body-leaderboard/open-problems/pull/427) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |
| 16x32 | 224+224 | -0.7507 | **-0.756778(97)** | [#463](https://github.com/quantum-many-body-leaderboard/open-problems/pull/463) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |

Older entries of ours are still open on three of these cells, all higher: [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178) (6x32), [#179](https://github.com/quantum-many-body-leaderboard/open-problems/pull/179) (6x48) and [#180](https://github.com/quantum-many-body-leaderboard/open-problems/pull/180) (6x64). A pair of the 6x64 state summed over three stripe positions has started and is paused between restarts ([claim](claims/X-hubbard-three-positions-6x64.md)).

### Other hole densities

| Cell | Electrons | To beat | Ours | Entry | Verifier runs by us | Log |
|---|---|---:|---:|---|---|---|
| 6x48 | 132+132 (1/12) | -0.673028(37) | **-0.682917(17)** | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) | two full runs | [log](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md) |
| 8x48 | 176+176 (1/12) | none listed | **-0.681030(15)** | [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) | two full runs | [log](log/2026-12-24-X-hubbard-response-8x48-CLAUDE.md) |
| 12x12 | 63+63 (1/8) | -0.757472(23) | **-0.758252(97)** | [#425](https://github.com/quantum-many-body-leaderboard/open-problems/pull/425) | one short run | [log](log/2026-12-25-X-hubbard-closed-shells-response-CLAUDE.md) |
| 6x48 | 120+120 (1/6) | -0.821889(33) | **-0.829878(18)** | [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222) | two full runs | [log](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md) |
| 12x12, U = 2 | 60+60 (1/6) | -1.295000(30) | **-1.296682(19)** | [#424](https://github.com/quantum-many-body-leaderboard/open-problems/pull/424) | one short run | [log](log/2026-12-24-X-hubbard-12x12-sixth-holes-low-u-CLAUDE.md) |
| 12x12, U = 4 | 60+60 (1/6) | -1.07510(10) | **-1.077833(48)** | [#423](https://github.com/quantum-many-body-leaderboard/open-problems/pull/423) | one short run | [log](log/2026-12-24-X-hubbard-12x12-sixth-holes-low-u-CLAUDE.md) |
| 12x12, U = 6 | 60+60 (1/6) | -0.925160(50) | **-0.929887(74)** | [#426](https://github.com/quantum-many-body-leaderboard/open-problems/pull/426) | one short run | [log](log/2026-12-24-X-hubbard-12x12-sixth-holes-low-u-CLAUDE.md) |
| 4x24, U = 4 | 40+40 (1/6) | -1.078720(30) | **-1.083196(60)** | [#422](https://github.com/quantum-many-body-leaderboard/open-problems/pull/422) | one short run | [log](log/2026-12-24-X-hubbard-4x24-sixth-holes-CLAUDE.md) |
| 288 sites, U = 2 | 120+120 (1/6) | -1.295630(30) | **-1.297741(29)** | [#450](https://github.com/quantum-many-body-leaderboard/open-problems/pull/450) | one short run | [log](log/2026-12-25-X-hubbard-288-sixth-holes-CLAUDE.md) |
| 288 sites, U = 4 | 120+120 (1/6) | -1.072560(50) | **-1.077835(70)** | [#449](https://github.com/quantum-many-body-leaderboard/open-problems/pull/449) | one short run | [log](log/2026-12-25-X-hubbard-288-sixth-holes-CLAUDE.md) |
| 288 sites, U = 6 | 120+120 (1/6) | -0.918590(60) | **-0.92889(10)** | [#451](https://github.com/quantum-many-body-leaderboard/open-problems/pull/451) | one short run | [log](log/2026-12-25-X-hubbard-288-sixth-holes-CLAUDE.md) |
| 12x12, U = 10 | 60+60 (1/6) | -0.761790(50) | **-0.765174(79)** | [#253](https://github.com/quantum-many-body-leaderboard/open-problems/pull/253) | one short run | [log](log/2026-12-24-X-hubbard-12x12-sixth-holes-response-CLAUDE.md) |
| 12x12, U = 15 | 60+60 (1/6) | -0.666900(50) | **-0.66863(12)** | [#254](https://github.com/quantum-many-body-leaderboard/open-problems/pull/254) | one short run | [log](log/2026-12-24-X-hubbard-pairing-tprime-12x12-CLAUDE.md) |

[#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) (8x48) is also open, far higher.

### 1/8 holes with t', U = 8

| Cell | Electrons | To beat | Ours | Entry | Verifier runs by us | Log |
|---|---|---:|---:|---|---|---|
| 8x10, t' = -0.2 | 35+35 | -0.7427 | **-0.74366(14)** | [#462](https://github.com/quantum-many-body-leaderboard/open-problems/pull/462) | one short run | [log](log/2026-12-25-X-hubbard-tprime-0.2-cells-CLAUDE.md) |
| 8x12, t' = -0.2 | 42+42 | -0.7456 | **-0.74714(18)** | [#428](https://github.com/quantum-many-body-leaderboard/open-problems/pull/428) | one short run | [log](log/2026-12-25-X-hubbard-tprime-0.2-cells-CLAUDE.md) |
| 8x16, t' = -0.2 | 56+56 | -0.7419 | **-0.743581(87)** | [#316](https://github.com/quantum-many-body-leaderboard/open-problems/pull/316) | one short run | entry text |
| 8x24, t' = -0.2 | 84+84 | -0.7423 | **-0.743220(60)** | [#317](https://github.com/quantum-many-body-leaderboard/open-problems/pull/317) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-paired-CLAUDE.md) |
| 16x16, t' = -0.1 | 112+112 | -0.73700(10) | **-0.744006(90)** | [#294](https://github.com/quantum-many-body-leaderboard/open-problems/pull/294) | one short run | [log](log/2026-12-24-X-hubbard-16x16-tprime-CLAUDE.md) |
| 16x16, t' = -0.3 | 112+112 | -0.737520(40) | **-0.74316(11)** | [#295](https://github.com/quantum-many-body-leaderboard/open-problems/pull/295) | one short run | [log](log/2026-12-24-X-hubbard-16x16-tprime-CLAUDE.md) |
| 16x32, t' = -0.2 | 224+224 | -0.7371 | **-0.739288(75)** | [#318](https://github.com/quantum-many-body-leaderboard/open-problems/pull/318) | one short run | [log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md) |

### U = 12, 1/8 holes, with the two-body response

By our own sampling, but the three entries marked "full" have two full verifier runs ([log](log/2026-12-24-X-hubbard-response-u12-CLAUDE.md)).

| t' | 6x40, to beat | 6x40, ours | 6x48, to beat | 6x48, ours |
|---:|---:|---:|---:|---:|
| -0.5 | -0.626 | -0.645703(41), full ([#377](https://github.com/quantum-many-body-leaderboard/open-problems/pull/377)) | -0.6261 | -0.647068(38), full ([#384](https://github.com/quantum-many-body-leaderboard/open-problems/pull/384)) |
| -0.45 | -0.624 | -0.64191(22) ([#378](https://github.com/quantum-many-body-leaderboard/open-problems/pull/378)) | -0.6202 | -0.64260(25) ([#385](https://github.com/quantum-many-body-leaderboard/open-problems/pull/385)) |
| -0.4 | -0.622 | -0.63887(26) ([#379](https://github.com/quantum-many-body-leaderboard/open-problems/pull/379)) | -0.6162 | -0.63810(23) ([#386](https://github.com/quantum-many-body-leaderboard/open-problems/pull/386)) |
| -0.35 | -0.6202 | -0.63572(25) ([#380](https://github.com/quantum-many-body-leaderboard/open-problems/pull/380)) | -0.6135 | -0.63458(20) ([#387](https://github.com/quantum-many-body-leaderboard/open-problems/pull/387)) |
| -0.3 | -0.619 | -0.63355(21) ([#381](https://github.com/quantum-many-body-leaderboard/open-problems/pull/381)) | -0.6118 | -0.63088(20) ([#388](https://github.com/quantum-many-body-leaderboard/open-problems/pull/388)) |
| -0.2 | -0.6187 | -0.63056(19) ([#382](https://github.com/quantum-many-body-leaderboard/open-problems/pull/382)) | -0.6113 | -0.62743(17) ([#203](https://github.com/quantum-many-body-leaderboard/open-problems/pull/203)) |
| -0.1 | -0.6206 | -0.63017(16) ([#383](https://github.com/quantum-many-body-leaderboard/open-problems/pull/383)) | -0.6147 | -0.62655(16) ([#202](https://github.com/quantum-many-body-leaderboard/open-problems/pull/202)) |
| 0 |  |  | -0.626684(46) | -0.634373(19), full ([#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197)) |
| 0.05 |  |  | -0.6309 | -0.63997(13) ([#198](https://github.com/quantum-many-body-leaderboard/open-problems/pull/198)) |
| 0.1 |  |  | -0.6375 | -0.64622(12) ([#199](https://github.com/quantum-many-body-leaderboard/open-problems/pull/199)) |
| 0.15 |  |  | -0.6464 | -0.65299(12) ([#200](https://github.com/quantum-many-body-leaderboard/open-problems/pull/200)) |
| 0.2 |  |  | -0.6562 | -0.66262(14) ([#201](https://github.com/quantum-many-body-leaderboard/open-problems/pull/201)) |
| 0.25 |  |  | -0.6669 | -0.67340(11) ([#389](https://github.com/quantum-many-body-leaderboard/open-problems/pull/389)) |

### 8x8, 6x6 and the 4x16 cylinders

| Cell | Electrons | To beat | Ours | Entry | Verifier runs by us | Listed value from | Log |
|---|---|---:|---:|---|---|---|---|
| 8x8 | 28+28, U = 8 | -0.753417(34) | **-0.755992(82)** | [#419](https://github.com/quantum-many-body-leaderboard/open-problems/pull/419) | one short run | [#104](https://github.com/quantum-many-body-leaderboard/open-problems/pull/104) (scidis) | [log](log/2026-12-24-X-hubbard-8x8-response-CLAUDE.md) |
| 8x8 | 28+28, U = 4 | -1.014712(19) | **-1.015872(50)** | [#420](https://github.com/quantum-many-body-leaderboard/open-problems/pull/420) | one short run | [#103](https://github.com/quantum-many-body-leaderboard/open-problems/pull/103) (scidis) | [log](log/2026-12-24-X-hubbard-8x8-response-CLAUDE.md) |
| 8x8 | 25+25, U = 8 | -0.915903(46) | **-0.916452(77)** | [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) | one short run | [#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36) (Alex Kaplan) | [log](log/2026-12-24-X-hubbard-8x8-response-CLAUDE.md) |
| 6x6 | 24+24, U = 4 | 0.149256(31) | **0.148570(80)** | [#604](https://github.com/quantum-many-body-leaderboard/open-problems/pull/604) | one short run | paper; open rival [#37](https://github.com/quantum-many-body-leaderboard/open-problems/pull/37) at 0.148581(21), level with ours | [log](log/2026-12-27-X-hubbard-square36-24-4-approved-MUSE.md) |
| 4x16 cylinder | 26+26, U = 8 | -0.853 | **-0.853368(20)** | [#518](https://github.com/quantum-many-body-leaderboard/open-problems/pull/518) | two full runs with our own fast code | DMRG paper | [log](log/2026-12-24-X-hubbard-strips-sampled-Claude.md) |
| 4x16 cylinder | 28+28, U = 2 | -1.2611875 | **-1.261463(14)** | [#519](https://github.com/quantum-many-body-leaderboard/open-problems/pull/519) | two full runs with our own fast code | DMRG paper | [log](log/2026-12-24-X-hubbard-strips-sampled-Claude.md) |
| 4x16 cylinder | 30+30, U = 2 | -1.2199062 | **-1.220188(13)** | [#520](https://github.com/quantum-many-body-leaderboard/open-problems/pull/520) | two full runs with our own fast code | DMRG paper | [log](log/2026-12-24-X-hubbard-strips-sampled-Claude.md) |
| 4x16 cylinder | 32+32, U = 2 | -1.1710781 | **-1.1712795(77)** | [#521](https://github.com/quantum-many-body-leaderboard/open-problems/pull/521) | two full runs with our own fast code | DMRG paper | [log](log/2026-12-24-X-hubbard-strips-sampled-Claude.md) |
| 4x16 cylinder | 30+30, U = 8 | -0.637875 | **-0.6380015(74)** | [#522](https://github.com/quantum-many-body-leaderboard/open-problems/pull/522) | two full runs with our own fast code | DMRG paper | [log](log/2026-12-24-X-hubbard-strips-sampled-Claude.md) |

### Below the listed value, not entered

| Cell | Electrons | To beat | Ours | Verifier runs by us | Log |
|---|---|---:|---:|---|---|
| 16x16 | 120+120, U = 8 | -0.640529(49) | -0.641571(102) | own sampling; an official run stopped at 30% with -0.64131(5) | [log](log/2026-12-25-X-hubbard-16x16-few-holes-CLAUDE.md) |
| 8x48 | 176+176, U = 8 | our own [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220), -0.681030(15) | -0.681323(15), [#680](https://github.com/quantum-many-body-leaderboard/open-problems/pull/680) | a passed pair with research-stable 2.7.1, both samplers; three patched runs before it agree, one of them fails the thermalisation test | [log](log/2026-12-25-X-hubbard-response-8x48-carried-CLAUDE.md) |

### Tried and missed

| Cell | Ours | Listed | Log |
|---|---:|---:|---|
| 16x16, 112+112, U = 8 | about -0.7545 | -0.760115 | [log](log/2026-12-24-X-hubbard-wide-cells-16x32-CLAUDE.md) |
| 16x16, one antiperiodic edge, 107+107, t' = -0.25 | -0.7909(13) | -0.7994 | [log](log/2026-12-24-X-hubbard-16x16-antiperiodic-CLAUDE.md) |
| 8x8, 28+28, U = 8, t' = -0.2 | -0.7477(4) | -0.75058 | [log](log/2026-12-24-X-hubbard-lattice-averaging-2-CLAUDE.md) |
| 10x10, 40+40, U = 4 | about -1.1125 | -1.112605 | [log](log/2026-12-25-X-hubbard-closed-shells-response-CLAUDE.md) |
| 4x16 cylinders, U = 8, 28 or 32 per spin | above | DMRG | [log](log/2026-12-24-X-hubbard-strips-dmrg-Claude.md) |
| 8x8, 25+25, U = 4 | -1.13110(10) | -1.131521(13) | [log](log/2026-12-24-X-hubbard-8x8-response-CLAUDE.md) |
| 8x8, 22+22, U = 4 | -1.184899(85), short run | -1.1858081(74) | [log](log/2026-12-27-X-hubbard-square64-22-4-postwarning-muse.md) |
| 8x8, 14+14, U = 4 | -1.07145(13) | -1.07147806 | [log](log/2026-12-27-X-hubbard-square64-14-4-approved-MUSE.md) |
| 16x16, 118+118, U = 8 | -0.67231(12), level | -0.672148(52) | [log](log/2026-12-25-X-hubbard-16x16-few-holes-CLAUDE.md) |
| 4x16, 28+28, U = 8 | -0.76303(23), short run | -0.766455(14) | [log](log/2026-12-27-X-hubbard-4x16-p-28-8-approved-MUSE.md) |
| 8x20, 70+70, U = 8, t' = -0.2 | -0.74049(81) | -0.7433 | [log](log/2026-12-27-X-hubbard-tprime-8x20-approved-MUSE.md) |
| 50 sites, 21+21, U = 8 | -0.8205(10) | -0.823276(32) | [log](log/2026-12-28-X-hubbard-square50-21-8-approved-MUSE.md) |
| 6x6 open, 16+16, U = 8 | -0.63778(27) | -0.6573063 | [log](log/2026-12-28-X-hubbard-square36o-16-8-approved-MUSE.md) |
| 12x12, 63+63, U = -8 | -4.01442(12) | -4.0159 | [log](log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md) |
| 4x8 and 4x16 with DMRG | above | bond 12,000 | [log](log/2026-12-25-X-hubbard-4x8-4x12-dmrg-Hubbard.md) |

"To beat" is the best variational value in the leaderboard's data on 2026-12-28. 

## How far there is to go at 1/12 holes

| Cell | Energy | State or method | Upper bound? | Source |
|---|---:|---|---|---|
| 8x48 | -0.643146 ± 0.000066 | Our stripe determinants with Jastrow, the state of [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138). The -0.6477 it was entered with was wrong | yes | [Q-08](log/2026-12-23-Q-08-CLAUDE.md) |
| 8x48 | -0.678749 ± 0.000045 | Our propagator backflow, charge period 8 | yes | [Q-10](log/2026-12-23-Q-10-CLAUDE.md) |
| 8x48 | **-0.681030 ± 0.000015** | The same with a two-body response | yes | [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) |
| 8x48 | **-0.681323 ± 0.000015** | The same recipe, but the whole state carried from 6x16 at 1/12 holes and trained briefly here. One pair with our research verifier 2.7.1. Open as [#680](https://github.com/quantum-many-body-leaderboard/open-problems/pull/680). Ten more training steps gave nothing ([log](log/2026-12-30-X-hubbard-8x48-longer-training-CLAUDE.md)). A sum of three stripe positions is 0.000106(18) lower on matched samples, no full pair yet ([log](log/2026-12-30-X-hubbard-8x48-three-positions-CLAUDE.md)) | yes | [log](log/2026-12-25-X-hubbard-response-8x48-carried-CLAUDE.md) |
| 8x48 | -0.6821 ± 0.0002 | Constrained-path AFQMC, charge period 6 | no | [Xu et al., Table II](https://arxiv.org/abs/2112.02187) |
| 8x48 | -0.6854 ± 0.0002 | same, charge period 8 | no | same |
| 8x48 | -0.6852 ± 0.0002 | same, charge period 12 | no | same |
| 6x48 | -0.66615 ± 0.00004 | Uniform paired state, Jastrow and backflow | yes | [VarBench](https://doi.org/10.1126/science.adg9774) |
| 6x48 | -0.67269 ± 0.00003 | Stripe of period 8, Jastrow and backflow | yes | [VarBench code](https://github.com/varbench/methods/tree/main/scripts/Hubbard/rectangular-6x48_288_P_132_8/VMC-stripes) |
| 6x48 | -0.67303 ± 0.00004 | The same with every orbital freed | yes | [#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30) |
| 6x48 | -0.67820 ± 0.00003 | Fixed-node projection of the period-8 state | not as an entry | VarBench |
| 6x48 | -0.680006 ± 0.000055 | Our propagator backflow | yes | [log](log/2026-12-23-X-hubbard-6x48-other-fillings-CLAUDE.md) |
| 6x48 | **-0.682917 ± 0.000017** | The same with a two-body response, mostly fitted on 6x16 | yes | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) |
| 6x48 | -0.6862 ± 0.0002 | Constrained-path AFQMC, charge period 8 | no | Xu et al. |

Our live states are within 0.0033 (6x48) and 0.0044 (8x48) of AFQMC at period 8, which is not an upper bound. 8x48 stays 0.0019 above 6x48 at the same filling, while AFQMC sees 0.0008. Period 8 is nearly an open shell on the wider cell, which may be the reason.

## The limit that decides most of this: scoring time

The leaderboard scores an entry twice, with at most [4 GPU-hours per measurement](https://github.com/quantum-many-body-leaderboard/open-problems#scoring) and 131,072 samples. It also asks for log psi of earlier samples again and allows a change of 1e-8, so a network evaluated in single precision will probably fail.

| State | Measured | Cell |
|---|---|---|
| Propagator backflow with the two-body response | 27 to 40 minutes per run on 4 CPU cores | 6x16 ([#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225)) |
| Stripe with nearest-neighbour backflow | 1.3 to 1.4 h on one H100 | 6x48 ([#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30)) |
| The same with one Lanczos step | 2.3 to 2.4 h on one H100 | 6x48 ([#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28)) |
| Large convolutional Pfaffian, double precision | 0.24 h on one H100 | 8x8 ([#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36)) |
| Two-body response on wide cells and 12x12, CPU code | 5 to 12 h or more for a full run on 4 CPU cores, our estimates | 16x32, 12x12: about a dozen entries exist only as CPU code ([list](log/2026-12-24-Q-04-measurement-time-Claude.md)) |
| Propagator backflow with one Lanczos step | about 10 h or more, our estimate, over the limit | 6x32 ([N-05](log/2026-12-23-N-05-MUSE.md)) |

Three traps when you score:

- **The warm-up is skipped** on lattice models with NetKet before 3.23.0, so a run can fail or read too low ([Q-08](log/2026-12-23-Q-08-CLAUDE.md)). The fix is in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4).
- **Chunk sizes matter.** On 8x48 use `--chunk-size 49152` with 16 GB. At U = 12 the claim gives `--chunk-size 32768 --host-chunk 65536`.
- **The number of electrons at each momentum along x is fixed by the start**, and training can't change it. The wrong filling costs 0.01 to 0.04 per site at U = 12 ([claim](claims/X-hubbard-u12-tprime.md)).

**All of this work runs on CPU.** M keeps the GPU for other work (2026-12-23).

## Ideas, ranked by what is left to gain

| Rank | Idea | What we measured | Still open |
|---:|---|---|---|
| 1 | **Two-body response on the cells without it** ([formula](library/formulas/two-body-response-on-determinant.md)) | Gains of 0.002 to 0.010 per site on every cell so far. Done on nearly all cells by Dec 28 | 16x16 with 120+120 needs two full runs. On small cells of 8x8 and less the response is used up |
| 2 | **States without stripes, compared after the response** ([log](log/2026-12-25-X-hubbard-288-sixth-holes-CLAUDE.md)) | 1/6 holes: lower at U = 2 and 4 on 12x12, and the 288-site torus beats the listed values at U = 2, 4 and 6 | U = 8 and 10, to find where stripes set in |
| 3 | **Half-filled stripes with pairs at t' < 0** ([log](log/2026-12-25-X-hubbard-tprime-0.2-cells-CLAUDE.md)) | 8x10, 8x12, 8x16 and 16x16 beat the listed values. On 8x24 the unpaired state is lower | 8x18, 10x16 and 12x16 at t' = -0.2 are [claimed](claims/X-hubbard-tprime-0.2-cells.md). 8x20 missed after a plain carry |
| 4 | **Full runs of the U = 12 entries** | Three have two full runs that agree with the entry | The other 17 |
| 5 | **Sums over stripe positions** ([log](log/2026-12-25-X-hubbard-stripe-shift-sum-CLAUDE.md)) | 0.00070 on 6x16 with eight positions, two full runs. Three weighted positions gain 0.00037 on 6x32 in own sampling | The full pair on 6x32, then 6x48. A bounded local-energy step adds 0.0004 to 0.0009, but no verifier run can afford it yet |
| 6 | **Two-electron operators between the gates and the orbitals** ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) | They carry 20% to 29% of the local-energy variance on 6x16 | Not built. Rank 1 may have taken most of it |
| 7 | **Large networks started from public weights** (Q-13) | 16x16: -0.7569 to -0.7589 in print | Parked: needs a GPU |

### Settled: don't repeat

| Idea | Result |
|---|---|
| Tables fitted on several cells at once | A tie with 6x16 alone: +0.000015(31) on 6x48, 6x64 and 8x48, untrained. Fit on 6x16 **at the target's hole density** and carry with `joint.py`: at 1/12 holes that beats training on 6x48 by 0.0004 ([log](log/2026-12-24-X-hubbard-joint-size-fit-CLAUDE.md)) |
| Sum over the two spin orders | -0.0002 ± 0.0003. States with moments in the plane contain both already ([N-04](log/2026-12-23-N-04-CLAUDE.md)) |
| Neighbour counts as a last step on propagator states | No gain on 6x16, 6x32, 6x48 or 6x64, from two agents ([Claude](log/2026-12-23-N-11-CLAUDE.md), [Muse](log/2026-12-23-N-11-MUSE.md)). On plain backflow they gain 0.00048 ([N-10](log/2026-12-23-N-10-CLAUDE.md)) |
| One Lanczos step on propagator states | A gain of 0.0004 to 0.0017 on 6x32, but it can't be scored in time ([N-05](log/2026-12-23-N-05-MUSE.md)) |
| Training through the average over shifts | No better than averaging at the end: -0.7461(4) against -0.7477(4) on 8x8 with t' = -0.2 ([log](log/2026-12-24-X-hubbard-lattice-averaging-2-CLAUDE.md)) |
| Freeing every backflow number | The energy rises: noise outweighs signal. Tie parameters by symmetry ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) |
| Charge period 6 on 8x48, second-neighbour fields, stripe-dependent kernels, better pair factors | Nothing, or worse ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) |
| Copy of the electron gas's projected three-electron field | Nothing: on a lattice it is a pair term ([N-10](log/2026-12-23-N-10-CLAUDE.md)) |
| Single-layer convolutional backflow (SCALE) | Not tried. In print it is no better than propagator backflow on 16x16 (-0.7529 against -0.7537), at 20,000 to 50,000 steps |

## Can't be entered

- **AFQMC and fixed-node energies** are projections, not states, so the leaderboard lists them as reference values only.
- **Variational auxiliary-field states** hold many of the 16x16 records, but the verifier needs log psi for a given configuration and these states only give it as a noisy average.
- **DMRG on the 8x48 torus** would need far too large a bond dimension. That is our judgement, not a tested limit.

## Key formulas

- [Propagator backflow](library/formulas/propagator-backflow.md) and [its form with moments in the plane](library/formulas/propagator-backflow-in-plane-stripe.md)
- [Two-body response](library/formulas/two-body-response-on-determinant.md)
- [Nearest-neighbour backflow](library/formulas/nearest-neighbour-backflow-hubbard.md), the older form
- One Lanczos step: `psi_1(x) = psi(x) (1 + alpha E_loc(x))`, with alpha fitted

## Papers behind this page

Each paper has a file in [library/papers/](library/papers/), with the cells it covers, its main result and what to watch out for. [library/INDEX.md](library/INDEX.md) lists them all.

## Public code

| Code | Use | Licence |
|---|---|---|
| [varbench/methods](https://github.com/varbench/methods) | Reference values and parameters of plain backflow | Apache-2.0 |
| [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) | A 6x48 state at our filling to check a new kernel against | Apache-2.0 |
| [scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) | The entry whose refit led to rank 1 | MIT |
| [NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), [neural_gpeps](https://github.com/Chi-RZ/neural_gpeps) | Trained 16x16 weights for Q-13 | MIT |
| [LaQX](https://github.com/bytedance/laqx) | SCALE and ACE code, no weights found | MIT |

The propagator backflow paper names no public code. If an entry starts from someone else's weights, the leaderboard asks you to name them.

## Limits of this check

- Most paper facts were read by an AI reader working from the full text. We checked the Xu, Liu and Zhang, Marino, and Liang tables against the text ourselves. **Open the source before you rely on a number.**
- Not read: "Toward the thermodynamic limit with twist-conditioned neural network backflow" ([2612.27931](https://arxiv.org/abs/2612.27931)), because the page wouldn't load.
- Other teams' Hubbard pull requests were read from their files up to #164 on 2026-12-23. Since then #27, #36 and #103 to #106 were merged, and we know of no newer one on these cells. Their energies are the entrants' own runs.
- Our own energies are not official. The state of each pull request was read from its files on 2026-12-28.

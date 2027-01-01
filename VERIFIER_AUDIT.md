# Historical verifier audit

**December 31 release audit.** [Frozen inventory, two-spin probes and fresh measurements](audit/verifier-dec31-release/README.md).
All 259 mixed-spin inputs passed a targeted boundary check. This does not resolve the earlier warm-up flags.
The new [plan](audit/verifier-dec31-release/recheck-plan.csv) prioritizes the 23 still-leading indexed estimates of the 43.
Check the attempt log and both cards before quoting any new measurement.

**December 26 follow-up.** [Changes through #593, evidence corrections and new checks](audit/followup/README.md) supersede the dated inventory below. The [full #39 pair](audit/followup/39-v22-pair.json) passed. **43 of the 44 originally flagged open checkpoints still need standard pairs.** We found 36 successful entries labeled as ordinary verifier pairs whose values match two accelerated first-sampler cards. Six other full spin pairs used a shortened warm-up. The [map](README.md) now counts 49 cells in its passed category, down from 81, without changing the energies. See [accelerated evidence](audit/followup/accelerated.csv) and [changed measurements](audit/followup/updates.csv) and [resubmissions](audit/followup/resubmissions.csv) before quoting a result.

[Experiment log](log/2026-12-26-X-verifier-pairs-Codex.md) · [Which pairs to run first](audit/followup/README.md#where-another-pair-matters-most) · [Spin batching tests](audit/followup/README.md#spin-batching-on-research-stable-26)

**[Recheck queue with one command per checkpoint](audit/followup/queue.csv).** This covers the flagged states and accelerated scorecards together. Use the checksums to distinguish submissions from earlier versions.

**Use −0.024498109 ± 0.000000408 Ha/e for research on the audited #39 state.** Both independent samplers passed with 65,536 samples each in [research-stable 2.2](audit/followup/README.md#full-research-pairs). The second warned on R-hat. This result agrees with the archived accelerated estimate and the current submission. It supersedes the smaller diagnostics for these weights.

**Confirmed short warm-up on closed #64.** Both original seed estimates and uncertainties match a [one-sweep replay](audit/followup/README.md#historical-seeds) to 1e−12. The 256-sweep line in the historical log is unreliable. For these weights, use the [full research-stable pair](audit/followup/64-pair.json) of −0.64511382 ± 0.00006839 per site. The second run warned about tails. The active #109 on the same cell used different weights and its own sampler. The [actual sweep counts](audit/followup/burn_probe.json) show how the defect depends on NetKet version.

**Confirmed short warm-up on closed #85.** Both original energies and both uncertainties matched the [one-sweep replays](audit/followup/lattice.csv) exactly. Both one-sweep screens passed without warnings, even with the wrong number of sweeps. The [new Hubbard pair](audit/followup/85-v22-pair.json) gave −0.19951516 ± 0.00015954 per site without warnings. This is 1.12 standard errors below the [exact expectation](audit/followup/README.md#pr-85-384-site-hubbard) of −0.199336183908284 for those weights. The submission was 2.44 errors above it. Both [#528 proposal seeds](audit/followup/README.md#checking-the-independent-qmbl-proposal) also match one sweep exactly. None of those four seeds reproduced the archived numbers with 256 sweeps. The two #528 first-sampler estimates combined to −0.19903940 ± 0.00017810 with one sweep and −0.19918359 ± 0.00017483 with 256. Request remeasurement with [counted sweeps](https://github.com/quantum-many-body-leaderboard/verifier/issues/2) before relying on that proposed #85 result. Use the exact value when evaluating this state. The six flagged open Hubbard submissions use different states.

**Which HEG results actually used the correction?** The [42 archived final steps](audit/followup/tuning.csv) all match the corrected build. None match the old build. Matching steps alone cannot confirm the kinetic energy. We replayed the retained samples for 12 of those 21 checkpoints. **All 24 corrected energies, errors and variances matched the archive within 1e−12, including both seeds on #115.** Twenty-three energies matched exactly. The remaining difference was 1.39e−17 Ha per electron on #77. None of the four old-kernel controls reproduced the archive. On #39 the [retained-sample replays](audit/followup/README.md#do-the-retained-energies-reproduce) with the corrected kernel reproduced both archived energies exactly. On the same seeds, the older build gave energies higher by 2.26 and 2.20 µHa per electron. For #249 both corrected energies also match exactly, while the older build gave energies lower by 0.87 and 2.09 µHa per electron. This supports retaining the archived numbers as accelerated evidence. It does not confirm the other sampler.

On all [6,656 fresh samples across 26 HEG checkpoints](audit/followup/sampled_heg.csv), corrected log amplitudes matched the packaged state within 3.85e−11 and wrapped phases agreed. The old code had configuration-dependent errors on every checkpoint. On [104 selected draws from the same samples](audit/followup/README.md#kinetic-energy-on-saved-samples), all saved kinetic energies matched an independent JAX calculation within 3.32e−12 Ha total. A clean corrected build reproduced every saved value exactly. All 104 old-build comparisons failed. The separate [3D kernels on #543 and #544](audit/followup/README.md#fcc-kernel-checks) matched the submitted FP64 amplitudes, gradients and kinetic energies on 12 configurations. All 18 [spin repeats](audit/followup/README.md#repeating-the-spin-comparison) finished. The short-warm-up effect reversed sign on #343 and #429. One slow chain dominated #344. A separate [16-chain diagnostic failed two local-energy checks](audit/followup/344-failed.json). The [complete JAX recalculation](audit/followup/344-replay.json) found 10 discrepancies in the early window and none in the late one. They changed the mean by less than 4e−9 per site. The short-minus-long gap of +0.01118 ± 0.00377 persisted. This diagnostic uses an independent sampler. Keep the uncertainty warnings.

**Reproducing Q-04.** The 110 accelerated scorecards match 55 archived parameter sets. Fifteen have since been replaced on their PRs. Use `python "$INDEX/library/recheck.py" PR --q04 --dir NEW` for those measurements. The [archive](audit/followup/previous_inputs.csv) recovers four more historical capped states on #40, #93, #130 and #139. Count those separately from the current entries. See the [kernel comparisons](audit/followup/previous_kernels.csv). On [58 of the 110 runs](audit/followup/burn_lengths.csv) the newer step-dependent HEG rule would continue at the historical stopping point. This comparison is separate from the lattice bug.

**Before reusing a number, match the state and checkpoint.** A pull request can replace its weights. See the [original per-PR audit status](audit/status.csv) for the earlier evidence and the [updated queue](audit/followup/queue.csv) for remaining work. Use [the archived inputs](audit/checkpoints.csv) for a reproduction, and use [the current state](VERIFICATION.md) for a new result. Only QMBL can issue an official measurement.

| What the audit found | What to do |
|---|---|
| 18 sampled spin entries reported a shortened warm-up. Six Hubbard submissions used a potentially affected scorer. | Keep those energies provisional until the same checkpoint has a corrected standard pair. |
| The old HEG evaluator disagreed with 20 open and two closed PRs on the fixed configurations. The corrected evaluator matched all 22 on log amplitude, phase and total kinetic energy. | Use the [corrected kernel](https://github.com/jjoshua2/open-problems/tree/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg) for research. Validate the actual run against the packaged state, including total kinetic energy. |
| Two exact Ising controls were rerun with the full warm-up. | With the [archived seeds on 2.6](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts), #67 passes and #68 fails mixing even though both energies are exact. |

**All 44 flagged open checkpoints now have fresh energy estimates.** Three have accelerated pairs with 65,536 configurations per sampler. The others use smaller diagnostics with the current operator or independent checks against it. The new #39 pair supersedes its diagnostic. **19 HEG and 24 lattice checkpoints still need a standard pair.** The two exact controls and the closed #64 and #85 pairs are separate. No submission changed.

**Where to spend the next full runs**

- Start with #343 and #344 for warm-up sensitivity. Use #183 to test for a chain that initially stays put. All seven Heisenberg screens moved in the same direction when the warm-up was lengthened.
- Keep #413 and #417 in view. The unusual initial differences shrank or reversed on independent repeats. The archived uncertainty warnings on #418 and #429 still matter.
- For the electron gas, start with #98, #158 and #336. Use independent starts and inspect mixing. #39 raised R-hat warnings in both accelerated runs.
- For Hubbard, start with #253 and #254. The six [16-chain follow-ups](audit/followup/README.md#matched-hubbard-windows) with 256 sweeps were within 1.29 combined errors of their submissions. None of the earlier four-chain diagnostics was more than 1.75 combined error estimates from the submission. Four chains cannot confirm the reported precision.

## Run one archived state

Use the [research environment](VERIFICATION.md) with `INDEX` set to an absolute path. Work outside the index. Each output directory must be new. The runner fetches just the pinned inputs for each supported state and verifies SHA-256 hashes. Use `--prepare` to cache them without scoring. Use `--cache` to choose a different cache. By default two fresh seeds are recorded before scoring.

```bash
python "$INDEX/verify.py" --pins
python "$INDEX/library/recheck.py" 183 --dir runs/183
```

The six Hubbard states compile C++ with g++ and the OpenBLAS bundled with NumPy. This works from the same index checkout. The helper verifies the [additional source hashes](audit/host_sources.json) and requests a fresh build for each pair. A clean pinned worktree can supply the sources with `--checkout` if preferred. The instance includes the reference rows at the time of the audit. Increase the time budget as needed.

```bash
python "$INDEX/library/recheck.py" 318 --prepare
python "$INDEX/library/recheck.py" 253 --max-hours 24 --dir runs/253
```

Require both scorecards, exit zero and `passed: true` in the summary. Inspect all warnings. Report failed or capped attempts too. Compare the result with the latest reference and check that the live entry still has the same weights. Keep screens, independent sampling and full pairs separate. No result in this audit updates a submission.

## What was inspected

[Scope](audit/scope.csv) covers all 429 PRs by jjoshua2 through #526. There are 393 submitted instances in 383 open PRs, plus 45 entries in closed PRs. #88 changes the schema and has no energy. This includes all 294 prior rows for our team in [the index snapshot](https://github.com/jjoshua2/open-problems/blob/39fe8d8122de26db52775231e424ed0393855133/data/entries.csv). The unit is a PR and instance, so multi-instance PRs count more than once. The input file pins use [this QMBL data revision](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data).

The initial scan counted #159 and #181 as open after obtaining their files separately. A check of every PR status corrected both to closed and expanded the archive to all 45 closed PRs. The scan used submission metadata, linked states, README files, logs, verifier versions and the history of the [Q-04 table](log/2026-12-23-Q-04-full-checks-Claude.md). Scope labels describe evidence for these specific defects. Unattributed historical runs, private runs, and unrelated errors remain possible. The scan does not certify every other entry.

## Electron gas

The [old kernel](https://github.com/jjoshua2/open-problems/tree/afc3ad7bd96d6f02bff0026a8fbc1871af5c15b8/research/fast-heg) missed state terms. The largest absolute log-amplitude error was about 37.28 on #158 among open PRs and 99.68 on closed #181. Such an error can change both the sampling distribution and local energies. The error on a fixed position does not tell us the energy shift.

| Affected implementation | Open PRs |
|---|---|
| Three-body cap or extended Slater–Jastrow form | #39, #48, #66, #74, #77, #133, #137, #249, #252 |
| Capped flow | #63, #96, #98, #114, #115, #116, #151, #152, #158, #336 |
| Extra backflow in a crowding state | #141 |

[Kernel comparisons](audit/kernels.csv) use eight reproducible uniform positions per cell, generated in FP64 with NumPy seed 913. Both kernels saw identical positions. The reference used the submitted state loaded in isolation by research-stable. We compared absolute log amplitudes and wrapped phases with tolerance 1e−7. The maximum corrected log error across the 22 open and closed entries was 7.08e−9 or less. All wrapped phase errors were zero. Nine controls also gave identical old and new values on these positions. Blank fields mean the comparison was not run.

For #39, #66, #77, #133, #137, #181, #249 and #252 we also compared total kinetic energy against the verifier's FP64 Hessian trace. Every old implementation failed and the largest corrected error was below 3.7e−12 Ha. Compiling the full matrix of second derivatives for #48 and the linearized gradient on #98 exceeded available memory. The separate [step-size checks](audit/finite-difference.json) agreed at two steps on #74. #48 and the #39 control were sensitive to step size. Keep those finite differences diagnostic only. A lower-memory cross-check used forward derivatives one coordinate at a time for #48, #74, #141, #358. The largest absolute corrected error for this group was 4.29e-13 Ha. Inverse flow checks used implicit derivatives for #115, #98, #116, #151, #152, #63, #96, #114, #336, #158. The largest corrected total kinetic discrepancy on those states was 2.21e-07 Ha. Kinetic comparisons use absolute plus relative tolerance, 1e−7 Ha plus 1e−7 times the reference magnitude.

**Which historical numbers used the bad kernel?** The test establishes susceptibility. It does not show that an entry was measured with that binary. The 20 open PRs describe their own samplers or other verifier builds. Sixteen have matching Q-04 rows. Closed #181 also has a matching row. The latest matching rows appeared after the relevant cap and backflow fixes were published. The table does not pin each binary. In particular #181's later loader change ignored unused duplicate parameters. Keep the original evidence labels and require a fresh pair before promoting a fast run.

For those 16 open entries, the two largest differences between the archived Q-04 table and the submitted energies were #137 (2.01 combined standard errors) and #115 (1.99). These differences use the printed Q-04 uncertainty and assume independence for scale only. A difference of this size across many comparisons cannot identify its cause. The 3.1 standard error disagreement between the two first-sampler seeds on #98 remains a separate failure.

The 97 revisions of the Q-04 log contain six replacements among the flagged entries. Comparing the last PR commit available at each posting time with the current checkpoint gives the following history. Posting time only approximates the time of the run.

| PR | Earlier µHa/e | Later µHa/e | Same weights across postings |
|---|---:|---:|---|
| #39 | −24497.00 | −24498.18 | No |
| #48 | −46310.82 | −46331.88 | No |
| #74 | −31842.21 | −31842.20 | Yes |
| #133 | −31909.69 | −31918.13 | No |
| #137 | −46259.97 | −46270.76 | No |
| #181 | −13459.29 | −13463.89 | No |

The earlier #39, #48 and #181 states had identical old and new kernel outputs on the test points. The earlier #133 and #137 states and the last archived #358 state failed the old evaluator and passed the corrected amplitude and phase comparison. #358 was closed. Its earlier sampler acceptance error is a separate issue. Preserve #98's seed disagreement and #158's crowded-start warning. #156 concerns [slow crystal mixing](log/2026-12-24-Q-04-low-density-burn-in-Claude.md), independent of the lattice warm-up error.

To reproduce the fixed comparison, use the pinned inputs and a fresh build. The helper downloads and hashes the reviewed source files, compiles with g++ in a new directory and records the binary digest. It is restricted to the archived states. The second command should return nonzero.

```bash
python "$INDEX/library/replay_heg.py" 39 --dir checks/39-fixed
python "$INDEX/library/replay_heg.py" 39 --old --dir checks/39-old
```

For #48, #74, #141, #358 or any of the ten capped flows, `--low-memory` computes the kinetic energy one axis at a time. This runs the isolated amplitude and phase comparison first. It then imports only a reviewed Python function with a matching source hash for directional derivatives. Both `comparison.json` and `directional.json` must pass. The [method notes](audit/README.md) explain the inverse map check.

```bash
python "$INDEX/library/replay_heg.py" 98 --low-memory --dir checks/98
```

Use `--amplitudes-only` for a smaller check. This omits the kinetic test. For a new state, save actual fast outputs on representative samples and use [compare-evaluators](VERIFICATION.md). Include configurations near the cap, crowded configurations and independent starts. Never resume from a sampler cache made with a different state or kernel.

## Lattice burn-in

[Verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2) describes the skipped sweeps. With NetKet 3.22.4 and the original sampler state, the old call could do just one sweep per 256-sweep chunk while logging the requested count. That means 16 of 4,096 for these spin states and 1 of 256 for these fermion runs. It affects the early samples. Agreement between two seeds that both started this way cannot rule out common bias.

| Risk from archived submissions | PRs |
|---|---|
| Spin, both samplers reported short warm-up | #183, #245, #246, #325, #343, #344, #429 |
| Spin, alternate sampler only with short warm-up | #244, #326, #412–418, #460–461 |
| Hubbard, potentially affected reduced runs | #253, #254, #318, #449–451 |

The 18 spin submissions explicitly describe the short warm-up. The six Hubbard entries describe or warn about the skip, but the saved logs alone cannot establish the actual number of sweeps. The patch in #449–451 enabled the tilted lattice. It did not fix burn-in. The new sampled scorer includes [that geometry](https://github.com/jjoshua2/open-problems/blob/11b6957fb0d763915cf98353b22322cf51a18628/research/hubbard-tilted/verifier-tilted-hubbard.patch) plus counted draws. Tests checked both the free and interacting ten-site spectra, and both 576-bond lists and the free spectrum on 288 sites.

**The reported error bars have a second limitation.** In the [archived gate messages](audit/reported_warnings.csv), 16 of the 18 spin submissions explicitly warned that the reported sigma was unreliable. At least one estimated Hill tail index was below two in each of those runs. The two exceptions are #183 and #244. This is a finite-sample indication of heavy tails. It cannot prove infinite variance. #413 reported 1.49 and #418 reported 0.97. Treat differences measured in units of those errors as descriptive only. A longer warm-up can remove a starting transient while leaving the tail problem intact.

[Original block analysis](audit/warmup.csv) uses the first available sampler in each log. When an intermediate cumulative mean exists, the shift after dropping its first block is `first_count × (final_mean − first_mean) / (final_count − first_count)`. The CSV converts that shift from total energy to energy per site. Nine logs permit this comparison. The largest shift was −1.01 of the original standard errors on #429. Fifteen logs have only a final mean. These overlapping subsets cannot supply independent errors or stand in for the missing burn-in.

The original scan left the effective warm-up on closed lattice entries #64 and #85 unknown. See the [seed replays](audit/followup/README.md#historical-seeds) for the updated evidence. Closed #353 explicitly switched it on. Keep the old invalid #138 trial and closed #243 separate from current entries. #138 subsequently reported corrected measurements. #286 used a working 256-sweep warm-up, shorter than the current spin protocol. #89 and multiple Hubbard and Hchain runs describe an explicit fix. Standalone samplers and exact MPS contractions do not acquire this defect from the version of NetKet installed alongside them.

## New measurements

[Full cards, diagnostics and plans](audit/runs/) · [Sampler results](audit/measurements.csv) · [Spin checks](audit/spin.csv)

### Standard research pairs

[The three full follow-up pairs](audit/followup/README.md#full-research-pairs) used research-stable 2.2. The historical controls in the table below used 2.1.

**[Current controls on 2.6](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts)** reproduced both energies exactly. The #67 pair passed. The #68 pair failed on the second sampler, with and without batching. The [exact 256-state calculation](audit/followup/spin-exact-68.json) confirms the state and explains why the 64 retained draws per chain are a poor test of mixing here. Use the deterministic energies. Never count #68 as a passed 2.6 pair.

[Control #67](audit/runs/67-strict.json) and [control #68](audit/runs/68-strict.json) passed again on [research-stable 2.1](https://github.com/jjoshua2/verifier/commit/71ff5a2be62c46ebd2417a82a247acbdadc0601e). The same seeds reproduced both energies. Count each control once. The new output includes `unreliable_sigma_seeds`, replaces non-finite diagnostics with null and records the affected fields. Invalid estimates disqualify the result.

| PR | Energy per site | Samples per sampler | Warm-up per chain | Result on 2.1 |
|---|---:|---:|---:|---|
| #67 | −2.127270558785069 | 65,536 | 4,096 | Passed |
| #68 | −1.0636352793925345 | 65,536 | 4,096 | Passed |

The two eight-site Ising controls have zero reported uncertainty. Independent diagonalization of all 256 basis states gave matching energies. #67 was five floating-point steps below the exact reference in total energy. The old pair rejected it. The first revision corrected the combination but still marked the single scores as records. [Version 2](https://github.com/jjoshua2/verifier/commit/a634f183511ade81d944d36e5c57b7dbe99a7556) applies one check throughout, never sets a record against an exact solution and writes JSON null for undefined significance. It allows 16 floating-point steps only when both uncertainties vanish. With any positive combined uncertainty, the original three-sigma rule applies.

### Accelerated HEG research runs

The PRs below switched from their earlier estimates to 16,384-sample runs. The [#39](https://github.com/jjoshua2/open-problems/commit/906e0bed3f5551a6fa43d8e12e4ca9197f0fce3b), [#249](https://github.com/jjoshua2/open-problems/commit/f1a3fa7d307f07962bd2db6ac73d1ccbb1aa3e27) and [#252](https://github.com/jjoshua2/open-problems/commit/a1367226604962c8b8199bc53c51e361e42e7bdb) earlier metadata each match the energy in the index snapshot. Each state commit and weight hash stayed the same across this switch. The difference between these numbers alone cannot be attributed to the fast evaluator.

| PR | Indexed Ha/e | Updated PR Ha/e |
|---|---:|---:|
| #39 | −0.024499258 ± 0.000000608 | −0.024498822 ± 0.000001084 |
| #249 | −0.085413582 ± 0.000004415 | −0.085413062 ± 0.000004951 |
| #252 | −0.146377057 ± 0.000003052 | −0.146392452 ± 0.000008965 |

| PR | Submitted Ha/e | Accelerated pair Ha/e | Seed difference in SE | Warnings |
|---|---:|---:|---:|---|
| [#39](audit/runs/39-cpu.json) | -0.024498822 ± 0.000001084 | -0.024498343 ± 0.000000422 | 0.81 | both rhat |
| [#249](audit/runs/249-cpu.json) | -0.085413062 ± 0.000004951 | -0.085409412 ± 0.000001776 | 0.51 | none |
| [#252](audit/runs/252-cpu.json) | -0.146392452 ± 0.000008965 | -0.146378271 ± 0.000003294 | 0.20 | none |

These are estimates for the same submitted weights. The #39 pair differs from the submission by 0.41 combined standard errors. Both seeds raised an R-hat warning. Retain that caveat even though the pair passed.

These three accelerated pairs used the [first research release](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c) with an [experimental change](audit/accelerated.patch) to the move and kinetic loops and the corrected C++ kernel. The second measurement used single-electron moves and finite differences. The original Ewald, repeat, statistics and physics checks remained active. Each completed sampler also compared 32 sampled positions against the packaged JAX kinetic and gradient calculations. Both seeds were recorded before scoring. These results are separate from an unmodified pair. Do not feed the accelerated cards into a new combination.

### Reduced electron-gas checks

The [small-run results](audit/heg_sensitivity.csv) cover 19 additional checkpoints, with PR status shown separately. We used four all-electron Gaussian chains with the corrected kernel, the verifier's step tuning, warm-up length, thinning and Ewald operator. We retained 32 draws per chain. The verifier independently replayed every retained amplitude and phase from the packaged state in FP64. The kinetic checks used the separate eight fixed positions described above. This screen skips the alternate sampler and the full physics gates.

13 of these 19 screens had split R-hat above 1.05. Such a short run can easily miss slow modes. Keep every result visible, including high R-hat and poor agreement. Compare the chain error with the error from blocks of 16. Neither gives a reliable confidence interval with so few draws. The CSV reports the larger as a sensitivity scale. Use the historical weights to repeat the check and open the individual JSON file for the chain means and early and late halves.

```bash
python "$INDEX/library/heg_sensitivity.py" 48 --dir checks/heg48
```

Among the 17 open small-run states, 12 had split R-hat above 1.05. The largest change in units of the combined sensitivity scale was #336 (+1.90). The worst absolute log-amplitude discrepancy over all 2,432 retained configurations was 2.52e-11. Correct wavefunction evaluation and convergence of the Markov chains are separate checks.

### Independent spin sensitivity checks

| PR | Historical per site | Long warm-up per site | Chains × kept | Shift in SE |
|---|---:|---:|---:|---:|
| [#183](audit/runs/183-long.json) | -0.49652747 | -0.4965496 ± 0.0000538 | 16 × 4096 | -0.34 |
| [#244](audit/runs/244-long.json) | -0.38607988 | -0.3861322 ± 0.0003797 | 4 × 256 | -0.14 |
| [#245](audit/runs/245-long.json) | -0.49718378 | -0.4973653 ± 0.0001563 | 8 × 512 | -1.14 |
| [#246](audit/runs/246-long.json) | -0.43998185 | -0.4399284 ± 0.0001398 | 8 × 512 | +0.38 |
| [#325](audit/runs/325-long.json) | -0.49098467 | -0.4910602 ± 0.0002174 | 8 × 512 | -0.34 |
| [#326](audit/runs/326-long.json) | -0.51042676 | -0.5104126 ± 0.0003595 | 4 × 256 | +0.04 |
| [#343](audit/runs/343-long.json) | -0.43949113 | -0.4396870 ± 0.0001864 | 4 × 256 | -1.05 |
| [#344](audit/runs/344-long.json) | -0.4926432 | -0.4930331 ± 0.0003068 | 4 × 256 | -1.27 |
| [#412](audit/runs/412-long.json) | -0.49239760 | -0.4924274 ± 0.0000891 | 4 × 256 | -0.33 |
| [#413](audit/runs/413-long.json) | -0.49215574 | -0.4923372 ± 0.0000416 | 4 × 256 | -4.11 |
| [#414](audit/runs/414-long.json) | -0.48629389 | -0.4863564 ± 0.0000745 | 4 × 256 | -0.76 |
| [#415](audit/runs/415-long.json) | -0.50948603 | -0.5095411 ± 0.0000733 | 4 × 256 | -0.74 |
| [#416](audit/runs/416-long.json) | -0.50926781 | -0.5092863 ± 0.0000352 | 4 × 256 | -0.48 |
| [#417](audit/runs/417-long.json) | -0.52316803 | -0.5230865 ± 0.0001638 | 4 × 256 | +0.50 |
| [#418](audit/runs/418-long.json) | -0.48593833 | -0.4861139 ± 0.0001268 | 4 × 256 | -1.36 |
| [#429](audit/runs/429-long.json) | -0.49665709 | -0.4962037 ± 0.0003896 | 4 × 256 | +1.16 |
| [#460](audit/runs/460-long.json) | -0.48578597 | -0.4859034 ± 0.0001098 | 4 × 256 | -0.94 |
| [#461](audit/runs/461-long.json) | -0.50912092 | -0.5091285 ± 0.0000320 | 4 × 256 | -0.22 |

The sampler used 4,096 actual sweeps per chain, 80% bond proposals and 20% unrestricted exchanges. It used [the independent C++ sampler](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/second). The error shown is the sample standard deviation of the chain means divided by the square root of their count. The research verifier evaluated the packaged JAX state and its own local-energy operator on the first and last retained configuration of every chain. Only results with that comparison complete are in the table. The maximum absolute discrepancy was 5.73e-09 in Pauli total energy.

[Block errors](audit/spin_blocks.csv) are reported for every completed spin diagnostic. Nonoverlapping blocks never cross chain boundaries. As a sensitivity check, compare the original result to the new estimate using the largest of the between-chain error and the block errors. This is an exploratory scale, with no guaranteed confidence level. A small sample of chains can underestimate the error.

**Why #413 deserves a follow-up.** Its initial four chains were unusually close together. Their standard error was 0.00004157 per site. Splitting each chain into four blocks of 64 draws gave a larger standard error of 0.00006971. The difference from the submission is -4.11 combined standard errors using chain means and -2.55 using the largest of the checked error estimates. A single outlier among many screens warrants a repeat. It cannot by itself establish a burn-in bias.

The [independent repeat](audit/runs/413-followup.json) used fresh seeds 74000413 and 74000414, 4,096 warm-up sweeps and 512 retained draws in each of four new chains. It gave -0.49222344 ± 0.00004861 per site by chain means. The largest block or chain error was 0.00006873, putting it -0.96 combined errors from the archived entry. The initial diagnostic motivated this repeat. Keep both results visible and use a standard pair for an energy claim.

```bash
python "$INDEX/library/spin_sensitivity.py" 413 --first-seed 74000413 --keep 512 --dir checks/413-repeat
```

These few-chain estimates can miss sectors. Compare the individual chain means as well as the pooled mean. The independent errors are often much larger than the original errors. A small difference cannot certify the published precision. For #344 the sampler also uses [the projected sum](https://github.com/jjoshua2/open-problems/tree/e46d1547afedae61b74869bd8df9ef3cedc75210/research/spin-phase-map/sum2). For any of the 18 pair states, reproduce the diagnostic with the command below. It checks the state hash and builds the pinned C++ sources in a fresh directory.

```bash
python "$INDEX/library/spin_sensitivity.py" 245 --dir checks/spin245
```

### What changes when only the warm-up changes?

For the [matched comparison](audit/warmup_contrast.csv) we used the same initial configurations and seeds in the independent sampler. We compared 64 retained draws per chain after 16 sweeps with the first 64 after 4,096. The short window gave a higher energy on 14 of 18 initial comparisons. For this comparison a higher energy is worse. The few chains in each run limit the precision of these comparisons. These are sensitivity tests of this sampler. The archived NetKet runs used other moves and many more chains, so the differences cannot be applied as corrections to submitted numbers.

The largest pattern by model was in the seven Heisenberg entries. **All seven had higher energy after just 16 sweeps.** Their median difference was 0.005734 per site. The ten J1–J2 states moved in both directions, with differences from -0.000648 to +0.000536. This grouping was exploratory. The independent sampler uses staged acceptance, which can have a different equilibration time from the original parallel tempering and exchange samplers. The comparison tells us where to prioritize long runs. It does not estimate what fraction of each published result came from burn-in.

For [#183](audit/runs/183-warmup.json), a chain repeated its first configuration for 44 consecutive draws after the short warm-up. After the long warm-up, all 16 chains changed configuration by their second retained draw. The archive keeps every chain, including the slow one. The paired standard error uses variation between chain differences. Four chains can give an unrealistically small value. Check the shifts directly before interpreting their size.

For [#417](audit/runs/417-warmup.json), short minus long was -0.0006478 ± 0.0001002 per site. A [fresh repeat](audit/runs/417-contrast.json) gave +0.0001310 ± 0.0001064. We selected this repeat after looking at the original windows. Keep the two experiments separate.

On the same #183 checkpoint, short minus long was +0.0143483 ± 0.0153650 per site. A [fresh repeat](audit/runs/183-contrast.json) gave +0.0042623 ± 0.0046036. We selected this repeat after looking at the original windows. Keep the two experiments separate.

```bash
python "$INDEX/library/spin_sensitivity.py" 417 --compare-short --dir checks/burn417
python "$INDEX/library/spin_sensitivity.py" 417 --first-seed 74000417 --keep 64 --compare-short --dir checks/repeat417
```

### Independent Hubbard sensitivity checks

| PR | Submitted per site | Diagnostic per site | Chains × kept | Shift in SE |
|---|---:|---:|---:|---:|
| [#253](audit/runs/253-hubbard.json) | -0.765174 | -0.7635807 ± 0.0009351 | 4 × 64 | +1.70 |
| [#254](audit/runs/254-hubbard.json) | -0.668632 | -0.6672116 ± 0.0008061 | 4 × 16 | +1.74 |
| [#318](audit/runs/318-hubbard.json) | -0.739288 | -0.7389655 ± 0.0011674 | 4 × 64 | +0.28 |
| [#449](audit/runs/449-hubbard.json) | -1.077835 | -1.0775573 ± 0.0001980 | 4 × 64 | +1.32 |
| [#450](audit/runs/450-hubbard.json) | -1.297741 | -1.2979371 ± 0.0002168 | 4 × 64 | -0.90 |
| [#451](audit/runs/451-hubbard.json) | -0.928890 | -0.9291090 ± 0.0005018 | 4 × 64 | -0.43 |

These [small diagnostics](audit/hubbard.csv) used four independent chains with 256 actual sweeps each. Each sweep attempted one move per site on average. The original C++ sampler used nearest-neighbor hops and unrestricted site exchanges with probabilities 0.75 and 0.25. Errors use a delete-one-chain jackknife. With only four chains they are especially uncertain. Shifts combine that estimated error with the submitted error in quadrature.

For #254 the checkpoint multiplies a base state by a factor depending on its local energy. We sampled the base state at four-sweep intervals and used the target-to-base squared amplitude ratio as a weight. The new verifier evaluated the target log amplitudes and local energies on all 64 draws. The weight-only effective sample size was 58.8 before accounting for autocorrelation. The ratio estimator can have finite-sample bias. Treat this result as an indication of scale only.

For the other rows we sampled the actual state. The new verifier evaluated the first and last configuration of each chain independently, using the submitted host and its own Hamiltonian. The largest absolute discrepancy in total local energy was 8.49e-07.

Reproduce any of these six checks with the helper below. It downloads the pinned inputs and compiles reviewed C++ sources locally. The #254 reproducibility run gave the same four chain means, weighted estimate and jackknife error.

```bash
python "$INDEX/library/hubbard_sensitivity.py" 254 --dir checks/h254
```

A [separate #253 run](audit/runs/253-screen.json) used the updated sampler with four chains, 256 warm-up sweeps and only 512 retained samples in total. Its final progress line corresponds to about −0.76705 ± 0.00087 per site. A non-finite statistic broke the experimental script's strict JSON export. Only the plan and progress lines survive, so the final gates are unknown. This partial run is excluded from the table.

A [separate #183 experiment](audit/runs/183-screen.json) used the second sampler and the compiled host with 16 chains. It kept 13,568 draws after 4,096 warm-up sweeps per chain and stopped with `time_cap`. It yielded -0.4966638 ± 0.0001350 per site. The warnings concern the number of chains, disagreement between error estimators and the tail estimate. Its chain count and budget exclude it from a standard pair.

## Remaining work

Use [the recheck queue](audit/followup/queue.csv) for **standard, same-checkpoint research pairs** on the remaining 19 HEG and 24 lattice entries from the original open set. The two exact controls and the closed #181 and #358 are separate. Check live weights before making a statement about a current PR. Look for the latest dated log alongside this snapshot. The CPU checks here establish neither an official energy nor a leaderboard improvement.

The initial #39 CPU screen reached 8,192 draws in about 48 minutes. A separate attempt under memory pressure stopped at 36,864 draws. We restarted both measurements with smaller batches and a longer time limit. Only the complete [2.2 pair](audit/followup/39-v22-pair.json) contributes to the research estimate. All six Hubbard entries still need standard pairs. The recovered #318 weights matched both the Git object ID and the submission SHA-256.

All 18 spin states have independent diagnostics. All still need standard pairs.

For prioritization, see [which cells have other open weights](audit/followup/README.md#where-another-pair-matters-most). Twelve of the 19 remaining HEG checkpoints have another open entry reporting a lower energy. The seven with no distinct open alternative in this snapshot are #114, #115, #141, #151, #158, #249 and #336. This comparison uses reported estimates only.

## Verifier regression tests

[Research-stable 2.6.1](https://github.com/jjoshua2/verifier/commit/5f3a27e68ebbe0c14becb8c9dae78904d83ebbf2) passed 31 focused tests covering the optional HEG band analysis, kinetic diagnostics and spin batching, plus all 55 index tests. All 67 files in the bundled runtime matched the fork export. The [audit queue](audit/followup/queue.csv) regenerated byte for byte. Keep the original revisions for earlier results.

[Research-stable 2.6](https://github.com/jjoshua2/verifier/commit/401432872cd9e4d9f1a6654582cfa901fca30089) passed 166 selected verifier tests on Linux CPU, FP64, Python 3.13.5, JAX 0.8.3 and NetKet 3.23.0. This included a full two-sampler Hubbard reference, checks for a short or missing warm-up, 13 spin batching tests and the 2.5 HEG diagnostics. Both optional chemistry tests skipped in the first pass were run separately with PySCF 2.15.0 and passed. Deprecation warnings remain in Equinox and the vendored forward Laplacian code. This was a targeted suite.

The spin sampler comparison exceeded its 18-minute test limit on the CPU. The [revised test](https://github.com/jjoshua2/verifier/blob/401432872cd9e4d9f1a6654582cfa901fca30089/tests/test_second.py) permits 90 minutes per sampler and explicitly requires 4,096 warm-up sweeps and at least 16,384 retained draws. The production caps, seeds and numerical assertions stayed fixed. An early negative test stopped at the local-energy check. Using the actual second estimator let the test reach the new probability check, which rejected a batch-dependent state as intended. The [index](VERIFICATION.md) passed 55 offline tests and the check of 55 accelerated labels. The [three single sweeps](audit/followup/README.md#spin-batching-on-research-stable-26) and [full controls](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts) are separate from these counts.

The [2.2 follow-up](audit/followup/README.md) passed 83 selected verifier tests, including the full small Hubbard pair, and 46 index tests. The index tests also passed with the 2.4 bundle. The index checks include rejection of incomplete or inconsistent replay evidence, endpoint failures, and direct enumeration of a six-spin Hamiltonian for the independent #344 arithmetic check. The production measurements above are separate from the tests.

We tested research-stable 2.1 with Python 3.13, JAX 0.8.3, FP64 and NetKet 3.23.0 on Linux CPU. The selected verifier suite passed 74 tests. The separately enabled Hubbard pair and two targeted sampler tests also passed. The Hubbard fixture used 131,072 samples per sampler and agreed with its analytically enumerated wavefunction. The burn-in regression counted 626 and 585 host calls on the two code paths, exceeding the 576 proposal calls needed for 40 warm-up and eight retained sweeps. The index passed 16 tests, including the helper that compares identical-length warm-up windows. The rest of the upstream suite was outside this test run.

## Reproducibility

The archive contains measurements from multiple verifier revisions. The run label, verifier source digest, checkpoint hash, protocol and both seeds identify a measurement. In the archived JSON, the machine name was removed, cache prefixes shortened and earlier nonstandard JSON infinity values preserved as strings. The old result files remain historical, including #67's initial failure. The [method notes](audit/README.md) describe the comparison files and limits.

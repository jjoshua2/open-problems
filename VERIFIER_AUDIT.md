# Historical verifier audit

**Before reusing a number, match the state and checkpoint.** A pull request can replace its weights. Use [the archived inputs](audit/checkpoints.csv) for a reproduction, and use [the current state](VERIFICATION.md) for a new result. Only QMBL can issue an official measurement.

| What the audit found | What to do |
|---|---|
| 18 sampled spin entries reported a shortened warm-up. Six Hubbard submissions used a potentially affected scorer. | Keep those energies provisional until the same checkpoint has a corrected standard pair. |
| The old HEG evaluator disagreed with 21 open checkpoints on a fixed test. The corrected evaluator matched all 21 on log amplitude and phase. | Use the [corrected kernel](https://github.com/jjoshua2/open-problems/tree/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg) for research. Validate the actual run against the packaged state, including total kinetic energy. |
| Two exact Ising controls were rerun with the full warm-up. | Use these to test a new environment. They cannot establish mixing on larger lattices. |

## Run one archived state

Use the [research environment](VERIFICATION.md) with `INDEX` set to an absolute path. Work outside the index. Each output directory must be new. The runner fetches just the pinned inputs for a JAX or Flax state and verifies SHA-256 hashes. Use `--prepare` to cache them without scoring. Use `--cache` to choose a different cache. By default two fresh seeds are recorded before scoring.

```bash
python "$INDEX/verify.py" --pins
python "$INDEX/library/recheck.py" 183 --dir runs/183
```

The six Hubbard states compile other files from their source tree. For example, for #253, use the exact source commit in a clean detached worktree. The helper checks the commit, source, weights and instance. The instance includes the rows used in this audit. Increase the time budget as needed.

```bash
git -C "$OPEN_PROBLEMS" worktree add --detach "$PWD/src253" 67378e5d941d1519530a408dcd24a41a7e711dd1
python "$INDEX/library/recheck.py" 253 --checkout "$PWD/src253" --max-hours 24 --dir runs/253
```

Require both scorecards, exit zero and `passed: true` in the summary. Inspect all warnings. Report failed or capped attempts too. Compare the result with the latest reference and check that the live entry still has the same weights. Keep screens, independent sampling and full pairs separate. No result in this audit updates a submission.

## What was inspected

[Scope](audit/scope.csv) covers 395 submission rows in 385 open PRs by jjoshua2 through #526 and 13 closed historical entries. #88 changes the schema and has no energy. This includes all 294 prior rows for our team in [the index snapshot](https://github.com/jjoshua2/open-problems/blob/39fe8d8122de26db52775231e424ed0393855133/data/entries.csv). The unit is a PR and instance, so multi-instance PRs count more than once. The input file pins use [this QMBL data revision](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data).

The scan used submission metadata, linked states, README files, logs, verifier versions and the history of the [Q-04 table](log/2026-12-23-Q-04-full-checks-Claude.md). Scope labels describe evidence for these specific defects. Unattributed historical runs, private runs, and unrelated errors remain possible. The scan does not certify every other entry.

## Electron gas

The [old kernel](https://github.com/jjoshua2/open-problems/tree/afc3ad7bd96d6f02bff0026a8fbc1871af5c15b8/research/fast-heg) missed state terms. The largest absolute log-amplitude error was about 99.68 on #181. Such an error can change both the sampling distribution and local energies. The error on a fixed position does not tell us the energy shift.

| Affected implementation | Open PRs |
|---|---|
| Three-body cap or extended Slater–Jastrow form | #39, #48, #66, #74, #77, #133, #137, #181, #249, #252 |
| Capped flow | #63, #96, #98, #114, #115, #116, #151, #152, #158, #336 |
| Extra backflow in a crowding state | #141 |

[Kernel comparisons](audit/kernels.csv) use eight reproducible uniform positions per cell, generated in FP64 with NumPy seed 913. Both kernels saw identical positions. The reference used the submitted state loaded in isolation by research-stable. We compared absolute log amplitudes and wrapped phases with tolerance 1e−7. The maximum corrected log error across the 21 open entries was 7.08e−9 or less. All wrapped phase errors were zero. Nine controls also gave identical old and new values on these positions. Blank fields mean the comparison was not run.

For #39, #66, #77, #133, #137, #181, #249 and #252 we also compared total kinetic energy against the verifier's FP64 Hessian trace. Every old implementation failed and the largest corrected error was below 3.7e−12 Ha. The matrix of second derivatives for #48 exceeded available memory during compilation. The separate [step-size checks](audit/finite-difference.json) agreed at two steps on #74. #48 and the #39 control were sensitive to step size. Keep those finite differences diagnostic only.

**Which historical numbers used the bad kernel?** The test establishes susceptibility. It does not show that an entry was measured with that binary. The 21 live estimates describe their own samplers or other verifier builds. Of these, 17 had a Q-04 table result. The latest matching rows appeared after the relevant cap and backflow fixes were published. The table does not pin each binary. In particular #181's later loader change ignored unused duplicate parameters. Keep the original evidence labels and require a fresh pair before promoting a fast run.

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

Use `--amplitudes-only` for a smaller check, especially on flow states. This omits the kinetic test. For a new state, save actual fast outputs on representative samples and use [compare-evaluators](VERIFICATION.md). Include configurations near the cap, crowded configurations and independent starts. Never resume from a sampler cache made with a different state or kernel.

## Lattice burn-in

[Verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2) describes the skipped sweeps. With NetKet 3.22.4 and the original sampler state, the old call could do just one sweep per 256-sweep chunk while logging the requested count. That means 16 of 4,096 for these spin states and 1 of 256 for these fermion runs. It affects the early samples. Agreement between two seeds that both started this way cannot rule out common bias.

| Risk from archived submissions | PRs |
|---|---|
| Spin, both samplers reported short warm-up | #183, #245, #246, #325, #343, #344, #429 |
| Spin, alternate sampler only with short warm-up | #244, #326, #412–418, #460–461 |
| Hubbard, potentially affected reduced runs | #253, #254, #318, #449–451 |

The 18 spin submissions explicitly describe the short warm-up. The six Hubbard entries describe or warn about the skip, but the saved logs alone cannot establish the actual number of sweeps. The patch in #449–451 enabled the tilted lattice. It did not fix burn-in. The new sampled scorer includes [that geometry](https://github.com/jjoshua2/open-problems/blob/11b6957fb0d763915cf98353b22322cf51a18628/research/hubbard-tilted/verifier-tilted-hubbard.patch) plus counted draws. Tests checked both the free and interacting ten-site spectra, and both 576-bond lists and the free spectrum on 288 sites.

[Original block analysis](audit/warmup.csv) uses the first available sampler in each log. When an intermediate cumulative mean exists, the shift after dropping its first block is `first_count × (final_mean − first_mean) / (final_count − first_count)`. The CSV converts that shift from total energy to energy per site. Nine logs permit this comparison. The largest shift was −1.01 of the original standard errors on #429. Fifteen logs have only a final mean. These overlapping subsets cannot supply independent errors or stand in for the missing burn-in.

Keep the old invalid #138 trial and closed #243 separate from current entries. #138 subsequently reported corrected measurements. #286 used a working 256-sweep warm-up, shorter than the current spin protocol. #89 and multiple Hubbard and Hchain runs describe an explicit fix. Standalone samplers and exact MPS contractions do not acquire this defect from the version of NetKet installed alongside them.

## New measurements

[Full cards, diagnostics and plans](audit/runs/) · [Sampler results](audit/measurements.csv) · [Spin checks](audit/spin.csv)

### Standard research pairs

| PR | Energy per site | Samples per sampler | Warm-up per chain | Result |
|---|---:|---:|---:|---|
| #67 | −2.127270558785069 | 65,536 | 4,096 | Passed |
| #68 | −1.0636352793925345 | 65,536 | 4,096 | Passed |

The two eight-site Ising controls have zero reported uncertainty. Independent diagonalization of all 256 basis states gave matching energies. #67 was five floating-point steps below the exact reference in total energy. The old pair rejected it. The first revision corrected the combination but still marked the single scores as records. [The current pin](https://github.com/jjoshua2/verifier/commit/a634f183511ade81d944d36e5c57b7dbe99a7556) applies one check throughout, never sets a record against an exact solution and writes JSON null for undefined significance. It allows 16 floating-point steps only when both uncertainties vanish. With any positive combined uncertainty, the original three-sigma rule applies.

### Accelerated HEG research runs

| PR | Submitted Ha/e | Accelerated pair Ha/e | Seed difference in SE | Warnings |
|---|---:|---:|---:|---|
| [#39](audit/runs/39-cpu.json) | -0.024498822 ± 0.000001084 | -0.024498343 ± 0.000000422 | 0.81 | both rhat |
| [#249](audit/runs/249-cpu.json) | -0.085413062 ± 0.000004951 | -0.085409412 ± 0.000001776 | 0.51 | none |

These are estimates for the same submitted weights. The #39 pair differs from the submission by 0.41 combined standard errors. Both seeds raised an R-hat warning. Retain that caveat even though the pair passed.

These used the [first research release](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c) with an [experimental change](audit/accelerated.patch) to the move and kinetic loops and the corrected C++ kernel. The second measurement used single-electron moves and finite differences. The original Ewald, repeat, statistics and physics checks remained active. Each completed sampler also compared 32 sampled positions against the packaged JAX kinetic and gradient calculations. Both seeds were recorded before scoring. These results are separate from an unmodified pair. Do not feed the accelerated cards into a new combination.

### Independent spin sensitivity checks

| PR | Historical per site | Long warm-up per site | Chains × kept | Shift in SE |
|---|---:|---:|---:|---:|
| [#183](audit/runs/183-long.json) | -0.49652747 | -0.4965496 ± 0.0000538 | 16 × 4096 | -0.34 |
| [#244](audit/runs/244-long.json) | -0.38607988 | -0.3861322 ± 0.0003797 | 4 × 256 | -0.14 |
| [#245](audit/runs/245-long.json) | -0.49718378 | -0.4973653 ± 0.0001563 | 8 × 512 | -1.14 |
| [#246](audit/runs/246-long.json) | -0.43998185 | -0.4399284 ± 0.0001398 | 8 × 512 | +0.38 |
| [#325](audit/runs/325-long.json) | -0.49098467 | -0.4910602 ± 0.0002174 | 8 × 512 | -0.34 |
| [#412](audit/runs/412-long.json) | -0.49239760 | -0.4924274 ± 0.0000891 | 4 × 256 | -0.33 |
| [#414](audit/runs/414-long.json) | -0.48629389 | -0.4863564 ± 0.0000745 | 4 × 256 | -0.76 |
| [#415](audit/runs/415-long.json) | -0.50948603 | -0.5095411 ± 0.0000733 | 4 × 256 | -0.74 |
| [#417](audit/runs/417-long.json) | -0.52316803 | -0.5230865 ± 0.0001638 | 4 × 256 | +0.50 |
| [#429](audit/runs/429-long.json) | -0.49665709 | -0.4962037 ± 0.0003896 | 4 × 256 | +1.16 |

The sampler used 4,096 actual sweeps per chain, 80% bond proposals and 20% unrestricted exchanges. It used [the independent C++ sampler](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/second). The error shown is the sample standard deviation of the chain means divided by the square root of their count. The research verifier evaluated the packaged JAX state and its own local-energy operator on the first and last retained configuration of every chain. Only results with that comparison complete are in the table. The maximum absolute discrepancy was 5.73e-09 in Pauli total energy.

These few-chain estimates can miss sectors. Compare the individual chain means as well as the pooled mean. The independent errors are often much larger than the original errors. A small difference cannot certify the published precision. For the supported pair states, reproduce the diagnostic with the command below. It checks the state hash and builds the pinned C++ sources in a fresh directory.

```bash
python "$INDEX/library/spin_sensitivity.py" 245 --dir checks/spin245
```

## Remaining work

Use [the queue](audit/checkpoints.csv) for **standard, same-checkpoint research pairs** on all 21 HEG and 24 lattice entries. The two exact controls are separate. Prioritize #98 for the earlier seed disagreement, #158 for mixing, #429 for chain spread and #318 and #449–451 for short Hubbard runs. Check live weights before making a statement about a current PR. Look for the latest dated log alongside this snapshot. The CPU checks here establish neither an official energy nor a leaderboard improvement.

The standard #39 CPU run completed only part of the first sampler in the time available. The first 8,192 draws took about 48 minutes. That pace would exceed the four-hour sampler budget. No partial standard result was used. The separate 16-chain sampler screen on #183 also has no completed pair. The six Hubbard entries still need corrected measurements. The 10 MB #318 checkpoint could not be transferred by the file connector. Its manifest uses the SHA-256 from submission metadata and checks it against a local checkout before scoring.

The spin diagnostics above cover 10 of the 18 flagged states. No completed, cross-checked spin diagnostic is claimed for #326, #343, #344, #413, #416, #418, #460, #461.

## Reproducibility

The archive contains measurements from multiple verifier revisions. The run label, verifier source digest, checkpoint hash, protocol and both seeds identify a measurement. In the archived JSON, the machine name was removed, cache prefixes shortened and earlier nonstandard JSON infinity values preserved as strings. The old result files remain historical, including #67's initial failure. The [method notes](audit/README.md) describe the comparison files and limits.

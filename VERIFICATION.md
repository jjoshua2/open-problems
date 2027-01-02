# Which verifier to use

**For research, pull `research-index` and run `verify.py pair`.** This branch contains the
[research-stable runtime](verifier/RESEARCH.md). The launcher checks its files before each run.
You can work offline after installing the requirements for most states. No submodule or second
branch needs to be kept up to date.

## What changed in 2.13.0

Use [`80662386`](https://github.com/jjoshua2/verifier/commit/80662386393c741bfb8d6677e5694ce928d00ee3) for new research runs. Keep active and interrupted pairs on their starting revision.
This is research-stable 2.12.1 plus [#73](https://github.com/jjoshua2/verifier/pull/73) and [#75](https://github.com/jjoshua2/verifier/pull/75), joined in [#78](https://github.com/jjoshua2/verifier/pull/78). Cards from different revisions still do not combine.

* [#73](https://github.com/jjoshua2/verifier/pull/73) corrects the degrees of freedom in the blocking error estimate (Jonsson 2018, Eq. 20). **The reported standard error can change** where blocking is the largest of the three estimates. It moved by at most 4.4% in 540 simulated runs. Energies, samples and limits do not change, but a result close to a limit that uses the standard error can pass or fail differently. QMBL v1.14.3 still has the old order, so its error bars can differ slightly.
* [#75](https://github.com/jjoshua2/verifier/pull/75) calls C, Python, PyTorch and Julia states directly in the second measurement, without padded rows. In small J1-J2 tests this was up to 2 times as fast. Energies are the same to the last bit, except for libraries whose own rounding depends on the batch.
* [#78](https://github.com/jjoshua2/verifier/pull/78) keeps `--chunk-size` and `--spin-batch` in force on that direct path.

## What changed in 2.12.1

Use [`4dde4503`](https://github.com/jjoshua2/verifier/commit/4dde4503fc3c7c25e0da3c8901693f5298761f08) for new research runs. Keep active and interrupted pairs on their starting revision.
This is research-stable 2.12.0 plus [#74](https://github.com/jjoshua2/verifier/pull/74), [#72](https://github.com/jjoshua2/verifier/pull/72) and [#76](https://github.com/jjoshua2/verifier/pull/76). Cards from different revisions still do not combine.

* [#74](https://github.com/jjoshua2/verifier/pull/74) drops all capabilities and sets `no_new_privs` in the isolated state process before the state runs. Isolation now requires `setpriv` from util-linux. Frames returned by the state process are limited to 256 MiB by default; `QMBL_MAX_FRAME_BYTES` changes that limit.
* [#72](https://github.com/jjoshua2/verifier/pull/72) disqualifies a non-accelerated pair if either sampler skipped the crowded-start check, as with `--no-heg-crowding`. Such a pair is neither verified nor claim-ready. Accelerated research-only pairs are unchanged.
* [#76](https://github.com/jjoshua2/verifier/pull/76) reuses the JIT-compiled Ewald map in `continuum.potential_energies`. The returned energies are bit-identical.

## What changed in 2.12.0

Use [`70050a3a`](https://github.com/jjoshua2/verifier/commit/70050a3a46e3ebc29f66d124198810e6b360d11e) for new research runs. Keep active and interrupted pairs on their starting revision.
This is research-stable 2.11.0 plus the merges since then. Cards from different revisions still do not combine.

* [#70](https://github.com/jjoshua2/verifier/pull/70) saves progress for `--plain` spin scores and pairs about every 30 minutes, during warm-up and during production. Repeating the same command continues from the save. A save from a different state, settings or verifier version is refused. An unbroken `--plain` run samples as before. This covers Heisenberg, J1J2, TFIsing and Shastry-Sutherland. `--plain` Hubbard and t-J runs still do not save, and neither do `--upstream` runs.
* [#65](https://github.com/jjoshua2/verifier/pull/65) sizes the sampling checks of spin-half MPS states from the largest charge sector and the QR workspace, under the existing memory ceiling. Every draw is kept. A check that cannot fit is reported as skipped. `--plain` keeps the original sampling batches.
* [#60](https://github.com/jjoshua2/verifier/pull/60), [#67](https://github.com/jjoshua2/verifier/pull/67) and [#68](https://github.com/jjoshua2/verifier/pull/68) change tests and the GitHub test groups only. Every test file now runs on each pull request, including the control tests outside `tests/` and the TeNPy checks. No scoring code changed in these three.

## What changed in 2.11.0

Use [`bcf4ff03`](https://github.com/jjoshua2/verifier/commit/bcf4ff03aa443d658e4a337144ad6b573a8effc7) for new research runs. Keep active and interrupted pairs on their starting revision.
The [December 31 audit](audit/verifier-dec31-release/README.md) links the tests and record checks. This pin includes
[the integration](https://github.com/jjoshua2/verifier/pull/58) and
[the final comparison checks](https://github.com/jjoshua2/verifier/pull/59).
The pair checks bind the instance, source, entry point and state. Keep the source tree as run.
Gas checks cover both occupied spins and retain comparison evidence through recovery.
Review complex variance, warm-up, drift, concentrated influence and sampler identity.
An interrupted or unqualified receipt with no estimate cannot establish an energy.

### What changed in 2.10.0

The [December 29 integration](log/2026-12-29-X-verifier-six-pr-integration-Codex.md)
and [December 30 release](log/2026-12-30-X-verifier-memory-recovery-Codex.md)
introduced the gas defaults and memory checks. The [later integration tests](log/2026-12-31-X-verifier-dec31-integration-Codex.md)
and [recovery controls](log/2026-12-31-X-verifier-dec31-merge-check-Codex.md) cover allocation retry, spin guide,
gas restart and boundary fixes through [1bf0d6e6](https://github.com/jjoshua2/verifier/commit/1bf0d6e6b5d6f5199e79c405b09b2e8c24070403).

### Additional 2.11.0 checks

[PR 61](https://github.com/jjoshua2/verifier/pull/61) adds checks on gas sample spacing,
restart boundaries, redraw counts and repeated amplitudes. The [downstream controls](log/2026-12-31-X-verifier-58-launcher-Codex.md)
rejected 36 inconsistent receipts on the tested build.
[PR 62](https://github.com/jjoshua2/verifier/pull/62) requires consistent Gaussian integral diagnostics
on import. Gaussian MPS cards need an agreeing contraction at a distinct cut or at least 32 checked
samples. Missing both makes the estimate a screen.

### Current defaults

Check the exact revision with `python verify.py --pins` before a new pair.

| Input | Default and checks |
|---|---|
| HEG2D and HEG3D | The verifier selects workers and uses a compiled kernel on supported CPU states. Inspect `speedups`, `heg_kernel.check` and the closing kinetic comparison in both cards. A fallback can leave only one sampler accelerated. |
| Crowded gas starts | Both ordinary and accelerated scores probe for hidden probability mass. Hidden weight fails. A borderline or unavailable check warns. A failed fast walk is retried with the packaged state. Keep the diagnostic and any fallback reason. `--plain` keeps this gate. `--no-heg-crowding` explicitly skips it and records a warning. |
| Spin states | Guided burn defers unused determinant work and counts startup once in the forecast. The sweep count, movement gates and production target are unchanged. |
| Sampled lattice states | Independent local energies omit zero-weight padding and adapt the number of rows per call. Inspect `speedups.energy_check` and the reason growth stopped. |
| Gaussian bases | Bind supplied orbitals with `--orbitals FILE.npz` or the MPS file. Use a well-conditioned frame. A sampled state can exceed 128 orbitals. The second estimate uses the verifier's operator. A submitted kernel must pass independent checks. See [large bases](verifier/RESEARCH.md#any-state-above-128-orbitals) for extra sampling noise and separate MPS limits. |
| General spin and lattice MPO contractions | Keep the raw and QR normalization comparison and at least 512 independent sampling checks per seed. Both seeds check one exact contraction. Review missing variance and cost limits separately. |
| MPS variance | Where applicable, equal channels in the squared operator are combined and checked against the full operator on a product state. Disagreement falls back. Inspect the variance cost and `speedups.variance_operator` if present. |

**Square 196 timing tests for the included proposal change.** [PR 34](https://github.com/jjoshua2/verifier/pull/34) reduced
median proposal CPU by 10.3% in the [native AVX-512 comparison](log/2026-12-30-X-spin-634-pivot-scan-Codex.md).
A separate [AVX2 compiler-target check](log/2026-12-30-X-spin-634-vector-width-Codex.md)
found a 10.8× improvement against the initial panel version when using four FP64 lanes.
The same signed-state library was used for both arms of each four-step comparison.
Do not multiply the speedups or extrapolate these timings to a pair. For signed-state
JAX diagnostics, single-CPU affinity can stall callbacks even with one numerical thread.
Allow several logical CPUs when repeating those tests.

### Closing memory on CPU

[PR 31](https://github.com/jjoshua2/verifier/pull/31) is included in this research snapshot.
For CPU electron-gas runs, closing checks compare XLA temporary and output bytes with half the available memory.
Oversized log-amplitude requests split into smaller calls in row order. The checks still use all positions.
The worker estimate also accounts for memory limits on parent Linux control groups. See the
[release checks](claims/X-verifier-memory-recovery.md) and
[184-electron replay](log/2026-12-30-X-heg184-closing-memory-Codex.md).

The estimate can miss later pressure. Leave memory headroom, especially on shared hosts.
The [allocation retry](https://github.com/jjoshua2/verifier/pull/32) is included.
Eligible HEG pairs, including `--plain` runs, save progress during sampling and before closing checks.
Use the original machine, command, directory, inputs, workers and verifier after an interruption.
Keep private progress files out of Git. Never reopen a verdict. See the [recovery protocol](verifier/RESEARCH.md#continue-a-stopped-lattice-run).

**Reading gas results.** A successful accelerated pair can have `passed: true` with
`mode: accelerated`, `verified: false` and `claim_ready: false`. Both accelerated samplers can use
the same forward Laplacian with independent packaged checks. Preserve that distinction even after a pass.
For standard research evidence from a supported gas, start a fresh pair with `--plain` and omit
`--heg-workers`. Never switch a live job. Review both crowded-start verdicts and any spared rows.
The upstream rehearsal pin stays fixed.

See the [trained-state timings](audit/trained-gas/README.md) and the [gas implementation](https://github.com/jjoshua2/verifier/pull/14).
The [113-electron rounds crystal](audit/heg113/README.md) requires its own evaluator.
The [compiler audit](audit/heg113/PRECISION.md) found a wrong sampling distribution even in an old
double build. Use packaged JAX as an independent reference for both sampling and local energies.
Report total pair time through the final checks.

**Offline experiments, December 29.** The [signed fcc cache and Ewald checks](audit/incremental/README.md)
and [held-out variance tests](audit/variance/README.md) are available in the verifier fork at
[f43cfbe2](https://github.com/jjoshua2/verifier/tree/f43cfbe21c784db636bade46177514a923e165c3/experiments).
They add no scoring flags or runtime changes. Keep the existing pin for measurements. Do not
estimate a pair from first-energy time alone or use an adjusted error bar to reduce the budget.

For an old result, check [the audit and recheck commands](VERIFIER_AUDIT.md) first.
The [follow-up](audit/followup/README.md) distinguishes code and weight changes from
new measurements. Inspect `evaluator`, `kernel_check`, `compression_kernel` and both sampler
variants, and match the exact seeds. Run `python "$INDEX/library/audit_evidence.py"` to catch
misclassified archived cards before updating the results table. Keep entries fixed after
measurement starts. See [QMBL's proposed guidance](https://github.com/quantum-many-body-leaderboard/open-problems/pull/529).
The archived runner verifies the state, parameters and instance against recorded SHA-256
hashes. A PR number alone can refer to several different states.
For a fresh measurement, use `reproduce` from the [queue](audit/followup/queue.csv).
This uses the current bundle. To reproduce one of the three archived 2.2 pairs
(#39, #64, #85), use `replay_research_pair` or the shorter form below.

```bash
python "$INDEX/library/recheck.py" 39 --replay-pair --dir runs/39-replay
```

The replay loads the original seeds, batch size and time limit from the saved plan.
It fetches the pinned verifier into the usual cache if necessary. No second branch
needs maintenance. Use `--replay-pair --prepare` to fetch without measuring.
For an exact comparison, match the recorded dependencies and hardware too.
Replaying the same seeds adds no independent measurement.

For the archived accelerated Q-04 scorecards use `python "$INDEX/library/recheck.py" PR --q04 --dir NEW`.
For the later submission snapshot omit `--q04`. The [resubmissions](audit/followup/resubmissions.csv)
#535, #537 and #538 quote accelerated runs from #151, #114 and #141 respectively.
Count them once and label them **accelerated, first sampler twice**. The recheck command
recognizes both numbers. Compare both source and weight hashes against
the live entry. [Fifteen earlier states](audit/followup/previous_inputs.csv) were replaced.
Use [the historical burn lengths](audit/followup/burn_lengths.csv) to check which runs would
have continued under step-dependent HEG warm-up. This is separate from the lattice discard bug.

| Job | Command after `python "$INDEX/verify.py"` | Evidence to record |
| --- | --- | --- |
| Check a new implementation before sampling | `probe --instance-file "$INSTANCE" --state jax:state.py:build --params params.npz --out probe.json` | Fixed-input diagnostic only |
| Select an idea or checkpoint | `score --seed 123 --min-samples 8192 --out screen.json …` | Screen or own sampling |
| Check a GPU or fast CPU evaluator | `compare-evaluators --configs candidate.npz …` | Fixed-configuration diagnostic |
| Measure a frozen sampled state | `pair …` | Research only, with both scorecards |
| Contract an MPS | `pair --mps state.h5 …` | Research contraction, with sampling checks and any warnings |
| Check an exact lower bound | `lower-check --instance-file "$INSTANCE" --certificate proof.json` | Separate certificate result, subject to the [registry rules](CERTIFIED_LOWER_BOUNDS.md) |
| Rehearse submission using the unchanged QMBL scorer | `--upstream pair …` in its own environment | Own verifier run if both full measurements pass |

Only QMBL can mark a result officially measured. Keep the existing [results](RESULTS.md)
categories intact. A successful research pair does not qualify for the unmodified-scorer column.
For already submitted states, inspect the current PR head and avoid pushing a change just to
repeat a measurement.

The [tiered Muse workflow](log/2026-12-25-X-tiered-verifier-rule-muse.md) still applies where
assigned. For a reduced submission estimate use `--upstream score` with a disclosed 8,192 to
16,384 samples, check `qualified`, and use a different seed and `--second` for close margins
(about three standard errors) or tail or mode warnings. Check smoothness, compression and kinetic
consistency before investing in longer runs. Preserve the reduced-budget label. This is a
single local estimate, outside the two-full-run evidence column. A patched scorer, including
one assembled from several pull requests, belongs under research even if the base is QMBL.

## Lattice checkpoints

Check the full revision with `verify.py --pins` and retain it until both samplers finish.
The checkpoint protocol was integrated at `c33ce403`. The original
[Integration results](log/2026-12-29-X-verifier-fast-resume-integration-Codex.md) and [recovery details](verifier/RESEARCH.md#continue-a-stopped-lattice-run)
cover [#19](https://github.com/jjoshua2/verifier/pull/19), [#22](https://github.com/jjoshua2/verifier/pull/22),
[#26](https://github.com/jjoshua2/verifier/pull/26) and [#27](https://github.com/jjoshua2/verifier/pull/27).

* Start each new research pair in a fresh directory. Eligible Hubbard, t-J and spin runs using
  `pair` or `score --out FILE` save progress automatically during burn and after each continuing
  block. Guided burn saves at sweep 4, then at intervals of up to 64 sweeps and after the 16
  ordinary sweeps. Check the log and the private `*.progress.npz` file. A failed write can
  leave a measurement running only in memory.
* For an interrupted job confirm the old process has stopped and no verdict exists. Keep the
  exact directory, seeds, files, scorer, machine, compiler, thread settings and time limit.
  **Repeat the same command.** Preserve the plan, reports and traces. Inspect `resumed_at` on
  each card. Elapsed time through the last save counts. A refusal calls for investigating the
  mismatch. Never splice cards, extend a time limit or reopen a passed or failed measurement.
* Spin diagnostics, compact second energies and eligible C host reuse now turn on automatically.
  Check `compact_fallback` and `spin_host_fallback`. A pace estimate can end a run that cannot
  fit its budget. Keep `cannot_finish_in_time` as an incomplete attempt. Use `--plain` to disable
  the automatic lattice features, including lattice progress saves. Explicit options still apply.
* Guide, hybrid production, trace and batching are choices. Passive reports alone cannot recover
  a job. Custom starts and early abort remain screens. Gas and open-space electron runs
  have separate recovery rules. Solids, basis-set hydrogen, impurity, MPS and upstream runs do
  not save progress. Never lift a checkpoint from a different pin.

The [old #634 run](log/2026-12-29-X-spin-634-hybrid-v2-pair-Codex.md) stopped at its last
observed sweep 4 with no checkpoint. See the [December 31 interruption report](log/2026-12-31-X-spin-634-private-recovery-Codex.md).

## Reading the #634 timing warning

The [December 30 replay](claims/X-spin-634-private-recovery.md) started at zero with the same state
and seeds on 248067cf. The earlier job's private restart data were lost. Keep the two attempts separate.
The December 30 host ran six OpenMP threads at normal priority. All guide counters and both movement
summaries matched the previous run at [68](audit/spin-634-private-recovery/warm-68.json) and
[132](audit/spin-634-private-recovery/warm-132.json). At [sweep 1348](audit/spin-634-private-recovery/warm-1348.json)
all 256 ladders had changed at physical temperature. There were no production samples.
The private restart file was unavailable on December 31. A summary cannot supply walkers or random state.
Use the [persistent host procedure](audit/spin-634-private-recovery/README.md) before any new attempt.

Across sweeps 5–1348, the observed average of 4.21 s per sweep projects to 4.80 h for the
guide including time already used. This assumes the same CPU availability. For a single interval use
the interval's `seconds` divided by its sweep count. The scorer's `seconds_per_sweep` field instead
reports the **fastest** of the last three warm intervals for the cap check. For example, sweeps
133–196 took 4.16 s each while the cap check used 3.08. Neither includes subsequent phases.

The [December 29 pair](claims/X-spin-634-fast-resume-pair.md) started on `c33ce403`. Its
[first checkpoint](audit/spin-634-fast-resume/first-save.json) is at sweep 4.
The [first warm save](audit/spin-634-fast-resume/warm-68.json) at sweep 68 passed readback.
After a confirmed interruption the runner continued from that checkpoint. The
[save at 132](audit/spin-634-fast-resume/warm-132.json) confirms the single resume at sweep 68.
Every ladder showed physical changes at 132 in that attempt. Assess mixing separately from movement. A gap between reports does not establish that
the process stopped. Check for a verdict and an active scorer before repeating a command.

| Observation | How to read it |
|---|---|
| [27.37 h](log/2026-12-29-X-sq196-06-634-guided-burn-timing-Hubbard.md) | Old preflight, one OpenMP thread, seed 9411829. The median warm rate of 22.51 s × 4,096 accounts for 25.61 h. The 16 ordinary sweeps add 1.75 h. |
| [145.43 h](audit/spin-634-fast-resume/burn-progress.json) | Cold guide projection only. The original calculation multiplies 511.294 s by 1,024 and counts the same 62.209 s of setup 1,024 times. |
| 127.76 h | Charge startup once. The first four timed sweeps took 449.086 s, or 112.27 s per sweep. This projection still exceeds the cap and excludes the 16 ordinary sweeps and production. |
| [62.75 h](audit/spin-634-fast-resume/warm-68.json) | First warm projection on the original scorer. Sweeps 5–68 took 3,524.92 s, averaging 55.08 s each. At that rate, 27.25 h would remain for the 16 ordinary sweeps, production and all other first-sampler work. This is only one warm interval. |
| [16.85 h](audit/spin-634-fast-resume/warm-132.json) | Second warm projection on the same verifier. Sweeps 69–132 took 899.39 s, averaging 14.05 s each. If sustained, 73.15 h would remain inside the first 90 h cap. This excludes downtime. |
| [7.53 h](audit/spin-634-private-recovery/warm-68.json) | December 30 replay. Sweeps 5–68 took 423.58 s, averaging 6.62 s per sweep. Guide only. The host, scheduling and verifier all changed. |

The first chunk includes a full boundary check. Compare warm chunks using differences of
elapsed time divided by differences of sweep counts. Keep ordinary sweeps and production
separate. At the December 29 job's nice level of 6, [four diagnostic batches](https://github.com/jjoshua2/verifier/tree/19f944f4d8ab837899bf63a2b1ee86af3edfbe2f/experiments/lazy_guide/scheduling.json)
spent 16.78 of 28.14 s waiting for CPU time. A [one-minute VM sample](https://github.com/jjoshua2/verifier/tree/19f944f4d8ab837899bf63a2b1ee86af3edfbe2f/experiments/lazy_guide/cpu_time.json)
recorded 52.7% steal time. The two observations overlap and were taken after the first save.
Neither can assign the exact cause of an earlier delay. For a new run, check available CPU
time before extrapolating from a shared machine. Keep active commands frozen.

[Verifier PR 29](https://github.com/jjoshua2/verifier/pull/29) corrects the cold estimate and
defers unused inverse updates. See the [separate experiment](claims/X-spin-634-lazy-guide.md).
It is included in 2.10.0 for new jobs only. The [longer-deadline regression tests](claims/X-verifier-cpu-deadlines.md)
ended [without a recovered verdict](log/2026-12-30-X-verifier-cpu-deadlines-Codex.md).

## What changed in 2.9.1

At the original 2.9.1 pin, add `--spin-host-dedup` to a **new** spin pair with `--state c:...`
only if each amplitude is independent of row position and batch size.
[Verifier PR 18](https://github.com/jjoshua2/verifier/pull/18) evaluates
consecutive identical C inputs once per NetKet energy callback and restores
all occurrences before summation. Proposals, repeats, dense checks and the
independent second estimator keep their original paths. This option works
with the hybrid guide and `--spin-compact`. It was opt-in at `0cc96966`. See [current defaults](#lattice-checkpoints).

Check the flag on both cards and `spin_host_work` on the first card.
[The v2 test](log/2026-12-29-X-spin-634-host-v2-Codex.md) saved 42.95% of the C energy inputs.
Actual savings depend on padding and batch size. The [guide timing experiment](log/2026-12-29-X-spin-634-burn-kernel-Codex.md)
was separate from the original 2.9.1 release and is included in the new pin.

## What changed in 2.9

For a **new research pair** on a costly balanced Heisenberg or J1–J2 determinant
state, [verifier PR 11](https://github.com/jjoshua2/verifier/pull/11) adds
`--spin-hybrid` alongside the required `--spin-guide FILE`. The guide alone
still changes only warm-up. With both flags the first sampler uses corrected
parallel tempering, four extra corrected physical paths and a full ordinary
physical exchange sweep. The second production sampler and both estimators
stay independent. The checked `--spin-compact` affects the second estimator.
The default sampler and upstream pin are unchanged.

```sh
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" --state "$STATE" --params "$PARAMS" \
  --configs "$REF" --spin-guide "$GUIDE" --spin-hybrid --spin-compact --spin-trace \
  --max-hours "$HOURS_PER_SCORE" --dir "$NEW_PAIR"
```

Supported guide sizes are 8, 16, 64, 96 and 196 spins. Check the [protocol
and numerical safeguards](https://github.com/jjoshua2/verifier/tree/54d4004743bd7a31a3a110ea9705d7ebd08de46b/experiments/spin_production).
Inspect `production_protocol`, `guided_production.physical_refresh`, physical
movement and swaps, both ESS and R-hat, mode and tail warnings, and agreement
between the two scores. Keep all failed and partial runs. The [256-chain
screen](log/2026-12-29-X-spin-634-physical-refresh-Codex.md) used archived starts and only 32 draws per chain.
It measures mixing and cost, with no full score. Budget separately for
warm-up, production moves, energies and checks. A shorter sampler alone
does not guarantee a four-hour score.

Keep all active pairs frozen, including 2.8.0 and preview `pt-full-physical-v1`.
The new protocol is `pt-full-physical-v2`. Never splice cards across revisions.

## What changed in 2.8

Research 2.8.0 adds open harmonic `QDot2D` states. [All 80 indexed inputs](audit/qdot/coverage.csv)
passed setup. Use ordinary `verify.py` with a JAX or Flax wavefunction. The upstream pin lacks
this scorer. Check [the calibration and prior upper bounds](audit/qdot/README.md) before choosing a row.

```sh
python "$INDEX/verify.py" info --instance-file "$INSTANCE"
python "$INDEX/verify.py" probe --instance-file "$INSTANCE" --state jax:state.py:build --params params.npz --seed 4101
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" --state jax:state.py:build --params params.npz --dir fresh-dot-pair
```

Use **total effective hartree** for both energy and uncertainty. Read omega from the JSON.
Check the [sample, burn and thinning requirements](verifier/RESEARCH.md#harmonic-quantum-dots),
the two derivative methods and all nine physics gates. Inspect `thermalisation` and
`kinetic_estimators` warnings. A passing pair is research evidence. The radial plausibility
check supplies no certificate. Preserve the exact lower and upper registries separately.

## What changed in 2.7

Use the pinned launcher for **new** research pairs across models. At safe checkpoints about every
two hours and before expensive work run `sh "$INDEX/start.sh" --check`. Refresh the clean index
with `sh "$INDEX/start.sh"` between jobs. Preserve earlier pairs, including partial ones, on their
original revision. Compare the evaluator in each card with the intended pin.

- For Heisenberg and J1–J2 keep the passive diagnostics and optionally add
  `--spin-trace` for replay. `--spin-compact` checks a faster second estimator against dense
  evaluations. For compatible paired states `--spin-guide weights.npz` changes burn-in with
  full-state correction. Pin the guide and report this separately. Keep `score --early-abort
  --abort-report pilot.json` and custom starts as screens, even if they finish. See the
  [spin modes and limits](verifier/SPIN_DIAGNOSTICS.md).
- 2.7.2 checks the HEG sampling clock between batches. Under the default budget, compression
  now keeps 32 positions per chain directly. Timeout and nonfinite stops report no estimate.
  Preserve `failed_stage` and `partial_energy_rows`. A running batch can exceed the cap.
  Budget separately for compilation and closing gates. See [the timed replay](audit/heg-reference/README.md).
- Hubbard and HEG use the same stable pin. Check [lattice](#lattice-checkpoints) and [gas](#closing-memory-on-cpu) recovery separately.
  Existing [HEG worker settings](#what-changed-in-262) still apply. Use separate experimental
  branches for new protocols until tested and pinned. Molecular lower-bound experiments
  still need their own revision.
- Impurity MPS is included. Patch 2.7.1 handles exactly constant sample values without
  manufacturing an error bar from rounding. The sampling and agreement checks still apply.

<a id="impurity-mps-preview"></a>

## Impurity MPS

For a fresh **research** pair on an Impurity HDF5 checkpoint, set `INDEX` to the absolute path
of this checkout. The launcher uses the same full pinned verifier for planning and scoring.
The first use fetches matching Hamiltonian data into the cache. Use a separate virtual environment.

```bash
python "$INDEX/verify.py" --pins
V=$(python "$INDEX/verify.py" --full --path)
python -m pip install -r "$V/requirements.txt" -r "$V/requirements-mps.txt"
export JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$INDEX/verify.py" pair \
  --instance-file "$V/instances/Impurity/TB-DMFT-SOC_19.json" \
  --mps state.h5 --dir runs/soc19-fresh
```

Use the matching current instance file and a new directory. Check the HDF5 against
the intended SHA-256 before starting. Preserve the plan, both logs and cards, entry
and summary. Check the revision, `research.impurity_mps` marker `endpoint-v1` and
`research.hamiltonian_sha256` in both cards. Each requires 512 or more independent
Born draws and passing sampling and charge gates. Two seeds use the same sampler.
Use `--impurity-preview` only to reproduce older `4ec3ca28` research cards.

Report the contracted **total trial energy**. Inspect `variance_total` and any
`variance_skipped` reason. Add `--no-mps-variance` only when the optional second
moment costs too much. The flag applies to both seeds. A small sample variance
can seriously understate the residual. Do not infer convergence from it, promote
a skipped sampling check, or call a research result official. [Replays, timings
and residual test](research/impurity-optimizer/README.md) include all three queued
checkpoints. Keep their entry branches fixed.

## What changed in 2.6.2

For a fresh CPU run on an expensive HEG state, try four workers with small
chunks. Use the same settings for both samplers. Version 2.10.0 selects workers automatically when omitted.

```bash
export JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python "$INDEX/verify.py" pair --instance-file instance.json \
  --state jax:state.py:build --params params.npz \
  --heg-workers 4 --chunk-size 4 --heg-residuals --dir new-cpu-pair
```

Each worker uses the existing local-energy calculation. The main thread
collects results in order, runs all checks and updates the chains. The
random stream and sample counts stay fixed. `--heg-workers` applies to
research `score` and `pair`. Multiple workers require the CPU backend.
Omit the option for upstream checks and on memory-limited machines.

Inspect `research.heg_workers` and `heg_workers` on each scorecard. More
workers use more memory and can contend with JAX's own threads. Compare
time per progress block after compilation on your own hardware. Only the
local-energy part can speed up. Budget for burn-in and final checks too.
Keep any active pairs on their original pin.

## What changed in 2.6.1

On square and simple cubic electron gases with 3–256 electrons, `--heg-residuals`
now includes `heg_diagnostics.bands`. It accumulates the local energy and Fourier
features over every measured configuration. No extra wavefunction calls are needed.
The work is optional and counts toward a timed run. Sampling rules, physics gates
and the existing residual fits stay the same.

Compare the slopes on the first half of the chains with the held-out half. A
negative slope favors increasing that log-amplitude coefficient locally. Look for
replication across move families. All columns are exploratory, correlated and
uncorrected for multiple comparisons. A slope cannot predict a finite energy gain
without the kinetic cost. See [definitions and units](verifier/RESEARCH.md).

The [square and cubic study](https://github.com/jjoshua2/open-problems/tree/research-heg-residuals-25/research/heg-residuals-25/followup)
tests the charge band near |h| = 7 in 2D, separate same-spin and opposite-spin
bands near |h| = 5 in 3D, and triples of reciprocal vectors in both cells.
Here the reciprocal vector is 2πh/L. Test proposed corrections on independent
chains, then run a fresh full pair on the frozen state. Finish existing pairs
at their original pin.

## What changed in 2.6

If a large JAX or Flax spin state runs out of memory during sampling, try
`--spin-batch 32`. It works with `score`, `pair` and `library/recheck.py`.
The default stays unchanged. The first spin sampler can ask the state for 4,096
configurations at once even with `--chunk-size 4`. The new option splits that call.
It keeps the 256 chains with 16 replicas, the 1,024 alternate chains, the
4,096 warm-up sweeps per chain and the full sample budgets. The first Ising
sampler's description now correctly says single flips.

Check the cost first. This command loads the pinned #344 state, compiles the
large call, executes the bounded one and compares 32 positions with individual
evaluations. It uses the full verifier checkout cached by the launcher.

```bash
D="$(python "$INDEX/library/recheck.py" 344 --prepare)"
FULL="$(python "$INDEX/verify.py" --full --path)"
python "$FULL/tests/bench_spin_batch.py" "$D" --batch 32 --seed 82420344
```

Adding `--sweep` runs one full tempering sweep and checks all physical chains.
On large CPU cases even one sweep can be expensive. This benchmark produces
no energy. On the audit CPU, a single #344 sweep took about 87 minutes
including compilation. Use a smaller state to test the full path. For example, on
an eight-site exact control, choose a new output directory and run

```bash
python "$INDEX/library/recheck.py" 67 --spin-batch 32 --dir runs/67-batched
```

For [fixed-seed regression checks](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts),
expect #67 to pass. On #68 the second sampler fails mixing with and without batching.
An independent enumeration confirms both energies. Keep the failed pair on record.

The time limit applies separately to each sampler. Budget for the actual device.
The generic local-energy comparison still uses up to 64 configurations per call.
The [technical notes](verifier/RESEARCH.md#research-stable-26) explain the limits.
Record `research.spin_batch` and check `kernel_checks[].spin_batch` for each block.
These compare the actual sampler log probabilities and retained amplitudes with
single-configuration evaluations. Never combine settings or pins. Keep the same
seeds when retrying a failed allocation and include earlier attempts in the log.
To replay [2.5](https://github.com/jjoshua2/verifier/commit/72f650077b96f8098e1c9b7b81d57251ea45caa5)
or [2.4](https://github.com/jjoshua2/verifier/commit/4f7505e76178f79dcd06a3a032a24abcd2b79f96),
use the original verifier commit and dependencies.

## What changed in 2.5

Both HEG samplers now report pointwise kinetic disagreements in µHa per electron.
See `heg_diagnostics.kinetic` in each scorecard. RMS and peak errors keep opposite
signs from hiding a problem in the mean. The report separately compares the original
recorded values, a fresh evaluation and the independent method. It splits each
comparison by nearest-pair distance and log amplitude. Proximity to a cusp or
a node is one possible explanation. Check batch sensitivity and step size too.

A large disagreement triggers at most eight step-doubling checks. Clean runs add
no wavefunction calls. These are advisories. Scoring, precision, thresholds,
the two samplers and the required budgets stay the same.

For physics work add `--heg-residuals` to the regular research `pair` or `score`
command. For example, from a JAX experiment directory with a fresh output path

```bash
python "$INDEX/verify.py" pair --instance-file instance.json \
  --state jax:state.py:build --params params.npz \
  --heg-residuals --dir pair-residuals
```

Read `heg_diagnostics.residuals` on both scorecards. The report holds out entire
chains and uses the positions already retained for compression. A negative R²
means the prediction did worse than the training mean. Treat the gradients as
suggestions for a new fit. Look for the same direction on independent samples
before investing in it. The verifier never learns or subtracts a correction from
the energy. See [method and limits](verifier/RESEARCH.md#research-stable-25)
and the [two rs 40 experiments](log/2026-12-26-X-heg-diagnostics-25-Codex.md).

## What changed in 2.4

HEG runs keep both samplers and FP64 estimators, including the independent finite
differences, adaptive burn-in, full Ewald sums and all compression maps. The scorer
checks the kinetic energies that contributed to the score against the independent
calculation on the same positions, in addition to comparing two fresh evaluations.
If `kinetic_paths` fails, inspect `recorded_max_diff` and `recorded_mean_gap`.
In particular, check whether the wavefunction or its derivatives depend on which
other configurations are in a batch.

Exported HEG states reuse a compiled function within one run. The verifier keeps
fewer positions in memory and processes the compression maps one at a time.
[Reproduction instructions](verifier/RESEARCH.md#reproduce-the-cpu-comparisons)
and the [benchmark log](log/2026-12-26-X-heg-verifier-efficiency-Codex.md) give
the tested cases and limitations. Finish ongoing pairs on their starting pin.
For a replay of 2.3 use [the previous verifier](https://github.com/jjoshua2/verifier/commit/4aeb6566713637aa94bbdd84e79a1c10ddc7d096).

Upstream PRs [#16](https://github.com/quantum-many-body-leaderboard/verifier/pull/16)
and [#17](https://github.com/quantum-many-body-leaderboard/verifier/pull/17) propose
the earlier constant-energy sampler and finite-value checks separately. The
`--upstream` pin remains unchanged.

## What changed in 2.3

For a new state implementation the optional `probe` command can reveal a broken symmetry,
wrong basis, bad file or invalid local energy before paying for a measurement. Use the
same `--instance-file` and state arguments as for `pair`, or `--mps state.h5`. Read the
[checks for each family](verifier/RESEARCH.md#before-paying-for-a-measurement). The probe
does no sampling and cannot confirm a record. Keep `compare-evaluators` for testing an
accelerated implementation against the reference.

- A failed or unusable first measurement now ends the pair. The runner preserves the
  plan, log, available card and a failed summary with `second_skipped`. Investigate
  `failed_checks` and `stop`. A warning or a poor energy alone still runs the second sampler.
- On sampled lattices, a hard kernel or repeat failure stops in that block. A time
  cap during warm-up stops before sampling. For an `incomplete` card expect null
  energy and uncertainty. Inspect `stop` and the work counts before restarting.
- Constant energy no longer bypasses checks for frozen chains or poor mode coverage.
  A zero reported error on a sampled state needs independent support. The scorecard
  reports the draw contributing most to the variance when the energy fluctuates.
- Check `burn_cap_seeds` and `skipped_kernel_check_seeds`. On MPS results,
  `sampling_cross_check_draws` gives both sample counts. A zero records a skipped check.
- Never combine across versions. Finish active pairs at the original pin. The
  [2.2 snapshot](https://github.com/jjoshua2/open-problems/tree/3920c76b5549e90e2bf2e824a23c276cb404401e)
  remains available for reproducing earlier work. The [evaluation and scope](log/2026-12-26-X-verifier-early-checks-Codex.md)
  distinguish setup checks, simulated scorecard errors and measured energies.

## What changed in 2.2

- Sampled research runs need a first and second sampler, including when using `combine` manually.
  Two runs of one variant are useful diagnostics. The combiner rejects them and recognizes
  the historical accelerated HEG markers. Deterministic MPS checks are separate.
- The first lattice evaluation bounds the number of connected configurations presented
  to NetKet at once on large JAX operators. This can prevent a memory spike even when
  `--chunk-size` already limits wavefunction calls. The [archived runner](library/recheck.py)
  also accepts `--chunk-size` and uses 4,096 by default for #85.
- If a scoring process exits unexpectedly, inspect `summary.json` for the stage, return code
  and last reported progress. If the whole job stops, keep the plan and logs. Use [lattice recovery](#lattice-checkpoints) where eligible. For an authorized technical
  retry on a pin without checkpoints, keep original seeds and use a new directory.
- Complete a running pair at its original pin. The [earlier audit runs](audit/followup/README.md)
  use 2.1. Reproduce them at [the old index revision](https://github.com/jjoshua2/open-problems/tree/08836dd27ce1baea26a7fb7423fb62af8a6fa1ab).
  Never combine cards from two releases.

## Setup

Use Linux or WSL with working user, mount, network and PID namespaces for the isolated state
loader. Keep the index in its [own worktree](README.md#working-on-something) and use an environment
outside it. The commands below assume the index is a sibling of the current repository.

```bash
export INDEX="$(cd ../research-index && pwd)"
git -C "$INDEX" pull --ff-only origin research-index
python3 "$INDEX/verify.py" --pins
python3.13 -m venv "$HOME/.venvs/qmbl-research"
source "$HOME/.venvs/qmbl-research/bin/activate"
python -m pip install -r "$INDEX/verifier/requirements.txt"
python "$INDEX/verify.py" --version
```

Repeat the install after a requirements change. Install `requirements-mps.txt` as well for MPS,
`requirements-chem.txt` for Gaussian bases, or the matching adapter requirements in the same
directory. For a CPU reference set `JAX_PLATFORMS=cpu` for the command. FP32 training or screening
on a GPU is fine. Freeze the checkpoint and ensure the packaged implementation actually computes
in double precision for the reference.

## Run from the experiment directory

Set `INSTANCE` to the current QMBL instance JSON with the correct reference rows. Match the
state specification and parameter file to the entry. Run `pair -h` for all options.

```bash
python "$INDEX/verify.py" info --instance-file "$INSTANCE"
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" \
  --state jax:state.py:build --params params.npz --configs reference.npz \
  --dir measurements/candidate-001
```

Use the independent FP64 reference table (`x`, `logpsi`) for `--configs` if available. If it is
missing, omit that flag and disclose that the log-amplitude check was skipped. For an MPS,
replace the state, parameters and reference arguments with `--mps state.h5`.

- Keep the worktree fixed until both runs finish. Use a new directory for every attempt. The plan
  records two seeds before scoring. The runner uses a standard and alternate sampler for sampled
  states. For an MPS, the seeds drive separate checks of the same exact contraction.
- Read `summary.json`, `entry.json` and both cards. Require exit zero and `passed: true`.
  Also check `mode` and the entry verdict. [Accelerated pairs](#what-changed-in-2100) have a separate result.
  Check `unreliable_sigma_seeds` and `nonfinite_fields_by_sampler`. The latter lists undefined
  values by JSON Pointer in first and second sampler order. A null diagnostic can occur
  on a small sample. Missing or non-finite energy and uncertainty fail the pair.
  Investigate any warnings. A crash, missing summary or failed gate leaves the result unresolved
  or failed. Retain the logs and avoid rerolling until a favorable pair appears.
- Check the tail gate in **each** scorecard. When it reports unreliable sigma, preserve the
  estimate and warning. Avoid using a sigma margin alone to rank states. Compare chain means,
  within-chain block errors, independent starts and the largest local energies. Increasing
  the warm-up alone cannot settle a heavy-tail warning. See [the audit](VERIFIER_AUDIT.md).
- Record the verifier pin, entry commit, checkpoint hash, instance, seeds, energy per site or
  electron, uncertainty, warnings and evidence class. Check the correct comparator separately.
  Even a successful pair can be worse than the existing state.
- For spin screening, `score --spin-burn 256` is available. Paired measurements use 4,096 sweeps.
  To test a long warm-up cheaply use `score --second --spin-chains 16` with the default
  warm-up. This stays a screen even at 65,536 draws. A full pair requires standard chain counts.
  Report actual `n_samples` because chain blocks can exceed the requested minimum.
  A single score can be `qualified: true` for its shorter run while still marked `screen`.
  HEG burn-in adapts to the step size. If mixing is suspect, compare distinct starts and a
  predeclared `--heg-burnin-refresh` pair. Report both outcomes and any burn cap or diagnostic warning.

## Compare FP32 or accelerated outputs

Save actual outputs on identical representative configurations to `candidate.npz`. Include
`x`, complex `logpsi` (phase in the imaginary part) and, when available, total `eloc` for a
lattice or total `kinetic` for continuous space. Keep all observables one-dimensional.
Check both general configurations and cases that stress new features such as amplitude caps.

```bash
JAX_PLATFORMS=cpu python "$INDEX/verify.py" compare-evaluators \
  --instance-file "$INSTANCE" --state jax:state.py:build --params params.npz \
  --configs candidate.npz --out replay.json
```

For HEG include `kinetic` and, where available, `eloc` (including Ewald) and `t_grad`
(half the squared norm of the complex log gradient). Use hartree for the full cell. Inspect
signed mean errors (candidate minus reference), RMS, worst rows and phases. Keep the default
reverse-mode check. For a second, derivative-independent diagnostic use the following command.

```bash
JAX_PLATFORMS=cpu python "$INDEX/verify.py" compare-evaluators \
  --instance-file "$INSTANCE" --state jax:state.py:build --params params.npz \
  --configs candidate.npz --chunk-size 4 --heg-fd-screen --out finite-differences.json
```

The screen uses a fourth-order difference of the wavefunction and can disagree even for
a correct implementation. Check the same rows without `--heg-fd-screen`. Keep both reports
and the original tolerances. The additional comparison has no role in the production score.

Inspect the reported dtypes, errors and tolerances. A pass only covers the configurations
and observables supplied. For the [fast HEG kernels](library/code/heg-fast-verifier-kernels.md),
use [the fixed revision and replay procedure](VERIFIER_AUDIT.md). Check fresh configurations
from the actual run too. An old shared library or a missing layer can change the distribution.
The [verifier guide](verifier/RESEARCH.md) includes tolerances and reproduction commands.

## Submission rehearsal

**Lattice caveat.** The unchanged upstream pin can silently shorten warm-up with its
NetKet 3.22.4 pin. The pair runner writes a sampling warning on that path. A local pass
still describes the upstream rehearsal. Check the same checkpoint with research-stable
before relying on an equilibrium estimate. HEG, continuum hydrogen and exact MPS
contractions use different sampling or evaluation code.

The `--upstream` switch selects a separate unchanged QMBL checkout. The same local runner
manages the two calls and checks the results. The two environments pin different NetKet
versions. Use fresh seeds and a separate output directory.

```bash
python3.13 -m venv "$HOME/.venvs/qmbl-upstream"
UP="$HOME/.venvs/qmbl-upstream/bin/python"
ROOT="$("$UP" "$INDEX/verify.py" --upstream --path)"
"$UP" -m pip install -r "$ROOT/requirements.txt"
"$UP" "$INDEX/verify.py" --upstream pair --instance-file "$INSTANCE" \
  --state jax:state.py:build --params params.npz --configs reference.npz \
  --dir measurements/upstream-001
```

For a task explicitly using the reduced workflow, one upstream measurement looks like this.

```bash
"$UP" "$INDEX/verify.py" --upstream score --instance-file "$INSTANCE" \
  --state jax:state.py:build --params params.npz --seed "$SEED" \
  --min-samples 16384 --out reduced.json
```

Install the upstream optional requirements too where needed. Check for changes to the organizer's
scorer and submission policy before submitting. The upstream pin is a reproducible baseline.

## Pins and maintenance

`--pins` reports the stable, upstream and Impurity preview revisions. `--path` prints the selected installation directory.
`--full` fetches the full research checkout, including tests and instances. The launcher uses
it automatically for Impurity data, `ed-gate`, `lower-bind` and `lower-check`. Use `--impurity-preview` only for historical replay.
The first fetch of each pin requires GitHub access. Clean detached checkouts are cached under
`~/.cache/qmbl-verifier` or `QMBL_VERIFIER_CACHE`. Keep results elsewhere.

This snapshot pairs research-stable [`80662386`](https://github.com/jjoshua2/verifier/commit/80662386393c741bfb8d6677e5694ce928d00ee3)
with [QMBL v1.14.3](https://github.com/quantum-many-body-leaderboard/verifier/commit/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be).
For maintainers, test changes in [the fork](https://github.com/jjoshua2/verifier/tree/research-stable),
then from the index worktree run the commands below. Review the diff and commit the entire
snapshot including its revision and checksums. The upstream pin in `verify.py` changes only
after a separate compatibility test.

```bash
python3 library/sync_verifier.py /path/to/verifier TESTED_COMMIT_SHA
python3 library/test_verify_launcher.py
python3 verify.py --pins
git diff --stat
```

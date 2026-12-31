# Physics research instructions

This file on [research-index](https://github.com/jjoshua2/open-problems/blob/research-index/AGENTS.md)
is the shared policy for every coordinator and worker, even when the code lives on another branch.
Use the [launch and handoff prompts](SWARM.md) across harnesses. Dated reports describe past runs.

## Start or resume

- Set `INDEX` to your own [dedicated checkout](README.md#working-on-something) of `jjoshua2/open-problems:research-index`.
  Run `sh "$INDEX/start.sh"` at launch, after a handoff and before each new item. Read the output.
  Copy the pre-claim `index_commit` into the claim and final log. If refresh fails, resolve it before reserving work.
- **Check for updates** before a new expensive job and at a safe checkpoint about every two hours
  while active. Run `sh "$INDEX/start.sh" --check`. It fetches the tip and lists changed instructions
  and verifier files without switching commits. Read changes, tell the coordinator what changed and
  defer pin changes until the next independent run. Between jobs run `sh "$INDEX/start.sh"` in a
  clean private checkout and record `python "$INDEX/verify.py" --pins`. If your launcher predates
  `--check`, refresh a separate checkout. With GitHub only, compare the branch tip and read the
  current files. If offline, report the last known commit and defer new reservations.
- **Coordinator** — assign a distinct instance, method and budget per worker. Pass the launch prompt
  along with the scope. Check each worker's reported revision, claim path and first stop condition
  before expensive work. If only the coordinator has index access, it owns the claim and log,
  sends the full briefing and pinned inputs to the worker, and checks for changes before redispatch.
- **Active runs** — finish or resume an existing pair in its frozen checkout. Refresh in a different
  checkout if needed. Never update a shared scorer underneath another worker.
  Keep the index and verifier out of entry branches. [Branch and submission rules](README.md#rules) apply.

## Choose one question

1. Follow the assigned goal and compute cap. If free to choose, open [progress](data/progress.csv),
   [results](RESULTS.md) and [reviewed leads](TRIAGE.md#what-to-try-next). Look for a decision a
   small test can change. Prefer verifying a credible gain with weak evidence, repairing a blocked
   comparison with a known fix, or transferring a controlled win to one held-out cell. For new
   coverage, pick a feasible untouched row with a baseline. Check `verifier_can_score` and resources
   first. For `QDot2D` the pinned upstream lacks support. Use [research coverage](audit/qdot/coverage.csv)
   and [calibration controls](audit/qdot/README.md) before reserving a dot. Check the existing
   [certified upper](CERTIFIED_FINITE_VARIATIONAL_UPPERS.md) and [lower](CERTIFIED_LOWER_BOUNDS.md)
   tables even when the progress row is unscorable. Report total effective hartree and both
   uncertainty and tail warnings. Use the exact trap frequency from the JSON.
   Break ties by cost to reach a decision and reuse on other cells. Proofs and unsupported
   models need their own validation route.
2. Search separately by exact instance, common spelling, method and closest ID. For example, from `$INDEX`

   ```sh
   python3 library/triage.py Hubbard/rectangular-6x32_192_P_84_8
   python3 library/triage.py Hubbard 6x32 --limit 20
   python3 library/triage.py stripe shift
   python3 library/triage.py F-223  # separate HEG retry example
   ```

3. Read [overlaps and pauses](claims/README.md), all matching open claims (increase `--limit` if
   truncated), latest log updates, nearest success and miss, and current entry head. Check aliases,
   sector, boundary, parent, checkpoint and units. A free filename does not imply a free row.
   `untouched` describes the progress table only. Check reservations, including blind trials and
   legacy claims, before dispatch. Use the [change audit](SWARM.md#check-adoption) between waves.
   For example, two claims can cover the same three-position 6×32 state under different names.
4. Judge the controls, independent evidence and scope. An F ID or agent name cannot retire a method.
   Follow the [retry guide](TRIAGE.md). Reopen a resolved miss only with a specific change.
   For example, [F-223](TRIAGE.md#what-to-try-next) needs a mixing check, while F-242 needs a
   stronger parent before repeating the same test.
   Reproduce the parent cheaply first. Change one thing at matched cost, keep fit and evaluation
   data separate and stop at the declared gate. Require independent confirmation or a scoped proof
   before dismissing a broader idea.

## Reserve before compute

Use the [claim steps](README.md#1-claim-it) and [template](claims/TEMPLATE.md). Write searchable
`system` and `method` fields, closest prior IDs, pinned control, change, minimum useful effect,
uncertainty rule and stop budget. Run `python3 library/triage.py --check-claim "$claim"`.
For multiple cells list the scope up front and copy that exact `system` header into each log.
Put the measured ID on each attempt. Reserve added cells separately before expanding a live job.
Wait for a successful push and check overlap again. If another worker got there first, release
your duplicate or agree on distinct tests. Append dated progress and pause conditions on long jobs.
For long jobs archive the completed measurements and a checksum manifest
at recoverable checkpoints. Keep private state and unfinished estimates
out of shared results. Keep one status in the opening `---` header. Release unused scope promptly. If the same environment
still blocks the same job, update the existing claim and log once with `unresolved` and the missing
capability. Resume only after the blocker changes. Hand off to an authorized worker when necessary.

## Measure the frozen candidate

Read [setup and commands](VERIFICATION.md#setup). From the experiment directory use
`python "$INDEX/verify.py" --pins` and record the actual evaluator revision separately from
`index_commit`. Freeze instance, code, weights, runtime, sampling plan and seeds for both runs.

| Job | Command after `python "$INDEX/verify.py"` | What to report |
|---|---|---|
| Implementation check or selection | `probe`, `compare-evaluators` or `score` | Diagnostic or screen, even for one full seed |
| Default research measurement | [`pair` in a new directory](VERIFICATION.md#run-from-the-experiment-directory) | Research only. Check both full samplers. MPS seeds check one contraction |
| Impurity MPS research | [`pair --mps`](VERIFICATION.md#impurity-mps) | The launcher fetches matching Hamiltonians. Use the contracted total. Both seeds use the same sampler. Keep the direct variance when affordable |
| Submission rehearsal | [`--upstream pair`](VERIFICATION.md#submission-rehearsal) in its own environment | Own verifier run only for a passing unchanged pair. Only QMBL can report official |
| Lower bound | `lower-check` on the certificate | Separate [certificate review](CERTIFIED_LOWER_BOUNDS.md) |

- For new work use the [current research pin](VERIFICATION.md#pins-and-maintenance) across models.
  **[Lattice recovery](VERIFICATION.md#lattice-checkpoints)** is automatic for eligible Hubbard,
  t-J and spin pairs. After interruption check the original process and verdict first. Repeat the
  identical command on the same machine and pin with the same directory, inputs, flags and seeds.
  Keep progress files private. Record `resumed_at`. Never reopen a verdict or combine different pins.
  [Spin reports](verifier/SPIN_DIAGNOSTICS.md), compact second energies and eligible C host reuse
  are on by default. Inspect fallback fields. Record guide, hybrid and trace choices. Early abort
  and custom starts remain screens. HEG and MPS have no lattice checkpoints.
- Keep `plan.json`, `summary.json`, `entry.json` and both cards. Require exit zero and `passed: true`.
  For [2.10.0 gas pairs](VERIFICATION.md#what-changed-in-2100), inspect `mode` and `entry.json` too.
  Even a passing `accelerated` pair stays separate from verified evidence. Review both crowded-start
  verdicts, any fallback and the kinetic checks. Use a fresh `--plain` pair for standard evidence.
  Inspect each sampler's warm-up, mixing, tails, `unreliable_sigma_seeds` and nonfinite fields.
  Preserve partial runs, failed gates and skipped checks. Never reroll for a pass or rank by unreliable SE.
- Report reduced, patched and accelerated runs separately. Two first samplers, repeated seeds and
  resubmissions cannot establish an independent pair. Keep solver estimates separate from verified gains.
  For [trained gases](audit/trained-gas/README.md#did-the-variance-reduction-transfer), group
  errors by shared starting configuration as well as by chain. The free determinant gain did
  not transfer to the 114 and 184 checkpoints. Preserve the failed 2D shift check.
  For [variance tests](audit/variance/README.md) fit on a separate pilot. Log raw and adjusted
  estimates, paired shift, chain errors and cost including the pilot. Keep raw scores, sample
  counts, failures and warnings intact. An adjusted estimate is diagnostic only.
  For large spin states check [batching](VERIFICATION.md#what-changed-in-26) and probability diagnostics.
  Make scorer changes in `jjoshua2/verifier` first.

## Close the loop

Copy [log/TEMPLATE.md](log/TEMPLATE.md) for gains, misses and interruptions. Keep one final header,
one row per attempt and durable links to commands, hashes and raw evidence. Cite the organizer’s report for official results. Record actual samples,
sampler, seed, burn, chains, precision, cost, signed effect ± uncertainty, units, warnings and retry
condition. Separate the parent comparison from the gap to the best entry. Use `none` for evidence
when blocked without results. For proofs and audits cite the check, scope and artifacts instead of seeds.
When recording earlier work without a claim, say it is retrospective and identify the snapshot
you reviewed. Never invent a reservation or startup receipt. Reserve new follow-up work first.

- `unresolved` means no usable result. `inconclusive` means measured but undecided.
- `failed` requires a passed control and decisive miss on the declared test. State exactly what lost.
  A sampler failure alone leaves the physics open.
- `helped` means the stated comparison improved. Use `mixed` and split divergent tests by objective or cell.

Run `python3 library/triage.py --check "$log" --claim "$claim"` from the index.
[Commit log, claim status and warranted table changes together](README.md#3-record-what-happened).
After submission, check that the exact PR and instance appear in both the entry table and
the generated results. Preserve older open entries. For own sampling with an unreliable
standard error, use `sampling with unreliable sigma` in both [data files](data/README.md).
Record the nominal error, warnings and independent verification status in the note.
For follow-up pairs stored in `audit/runs/<PR>-*/`, keep the plan, both cards,
summary, entry if produced and any failed attempts together. Check the
[evidence audit](library/audit_evidence.py) for stale rows. Match the actual
submitted source and checkpoint before upgrading the label. See [#583](log/2026-12-31-X-heg583-pair-reconcile-Codex.md).
Return the claim, log, evidence level, decision and next test to the coordinator.

## Before reusing an energy

Match PR, source and checkpoint SHA-256 against [the audit](VERIFIER_AUDIT.md), [status](audit/status.csv),
[changed submissions](audit/followup/README.md), [resubmissions](audit/followup/resubmissions.csv) and
[protocol labels](audit/budget/README.md). Run `python3 library/audit_evidence.py` and
`python3 library/triage.py --audit`. Separate the quoted estimate from later checks. Treat flagged
warm-up runs as provisional. Inspect cards even when a log says official. Preserve live entry branches.
Use `python "$INDEX/library/recheck.py" PR --dir NEW` for archived inputs. Add `--q04` for the
earlier weights on 15 PRs. Label the repeated C++ cards **accelerated, first sampler twice**.

For HEG, compare accelerated amplitudes, phases and kinetic energies to the packaged state and
record the kernel commit. Check `heg_diagnostics.kinetic` on each card. Use `--heg-residuals` for
held-out analysis and compare `heg_diagnostics.bands` across moves on square and simple cubic cells.
Check memory before [parallel evaluation](VERIFICATION.md#what-changed-in-262). Fix worker count and
chunk size for both runs. Keep advisories separate from gates. Freeze any refit and run a fresh pair.

For new accelerated HEG work read the [114-electron replay](audit/heg-reference/README.md).
Use identical rows for reference and candidate, including crowded inputs, relative phase,
`kinetic`, and when available `t_grad` and `eloc`. Check signed bias and worst differences.
[`--heg-fd-screen`](VERIFICATION.md#compare-fp32-or-accelerated-outputs) is a separate diagnostic.
Never promote a failed screen to a physics loss or replace the ordinary replay with a screen.
Record actual step and block timings, closing-check cost and peak RSS separately from projections.
Before a large HEG pair, [check the two sampler budgets separately](audit/heg-reference/README.md#can-both-scores-fit)
using measured move and energy times. See the [signed displacement pilot](audit/heg-reference/PILOT.md)
for cancellation and cost limits and the [184-electron timing correction](audit/swarm/verifier-followup.md).
**Before using either rounds trainer**, read the [precision audit](audit/heg113/PRECISION.md).
Record source, binary, compiler and flags. Compare the sampler's relative log amplitudes,
signs, drift and local kinetic energies on identical rows against packaged JAX x64.
The old 3D double build can agree with float and still sample the wrong distribution.
A relative amplitude error requires fresh chains. For an energy-only error rescore
saved positions and repeat affected fits. Use validated double for comparisons
and second-order liquids. See [rounds #64](https://github.com/jjoshua2/open-problems/pull/64)
and [FCC #65](https://github.com/jjoshua2/open-problems/pull/65) for build tests.
For the FCC rounds engine, run the [fixed 136-electron probe](audit/gas-transfer/COMPILER.md)
on each new host or binary. The old GCC 14 build matched gradients but missed
local energy by 7,200 µHa/e. A pass covers this fixture only. Check the target state too.
Use the [BCC 64 example](audit/bcc64/REPLAY.md) for a paired retry.
Freeze a matched refit as well as the original parent. Hold out whole chains
from both starts, recompute weights for each omitted chain and give the raw
difference before any variance adjustment. Report failures on either start.
When transferring a fitted round, [freeze the donor and separate amplitude and motion](audit/gas-transfer/README.md).
Count replays of the original test chains once. Record fresh evidence separately.
For a linear refit, log signed overlap, largest normalized weight and effective
weight count on fit and test chains. If a few rows drive the fit, flag weak
support and leave the physics open. For FCC pair lifts, [limit the signed ratio on fit rows](audit/gas-refit/README.md#fcc-136)
and check cancellation and both kinetic estimators on the compressed pair
before sampling. [Check paired influence](audit/gas-order/README.md#fcc-136) even when
weights look uniform. Recompute the gain leaving out each chain, report sign reversals
and check any dominant position independently. Keep all observations in the result.
For [FCC 136 at rs 30](audit/gas-warm/README.md#fcc-136), record motion per
chain during warm-up and the first log magnitudes. For new solver screens
use the [tested mixed launch](audit/gas-warm/production.py). Keep the
Metropolis acceptance test and all production draws. Compare early and late
influence rates by start, and check split R-hat on the signed amplitude ratio.
High effective weight count alone missed slow mixing. Keep scorer protocols frozen.
For FCC fluids with both spins, check [the rechecks](log/2026-12-30-X-fcc-spin-evidence-Codex.md)
before choosing a baseline. Track D, the number of opposite-spin pairs minus
same-spin pairs within 2 rs using nearest periodic images. Count each pair
once. Compare D and energy across contrasting spin starts and time halves.
Preserve the original score and mark it unreliable if the estimates drift.
For solver pilots, [test symmetric exchanges](audit/gas-replica/README.md#fcc-136)
with the full Metropolis correction. Report accepted swaps, signed-ratio
R-hat, bulk and tail ESS per second and the cost of launch and calibration.
Keep every observation, including relative sign changes. A faster ratio
alone does not validate the energy. At rs 30 on #465, start with the
[long test](audit/gas-replica/README.md#long-confirmation-from-opposite-spin-patterns)
of ten drift, two plain and eight swaps per cycle. After mixed launch use
128 extra burn cycles and 2,048 production cycles. Check ratio, D and
parent log R-hat below 1.01 in each half. The [fresh FCC test](audit/gas-energy/README.md#fcc-136)
narrowly passed on the parent. For the reverse check use new chains on
the trial, track the inverse ratio and preserve every extreme.
In deletion studies, record how many observations the blocking routine uses.
A drop from 32 to 31 chains can halve that window. Report a common
block-length sensitivity alongside the unchanged primary error.
For [BCC trajectories](audit/gas-warm/README.md#bcc-64), record order through warm-up,
correlation time, block spacing and gain by start and time. Check each group's chain count.
At [BCC 64, rs 100](audit/gas-energy/README.md#bcc-64), distinguish a
matched gain from an independently measured lead. Account for uncertainty
on both sides before funding another long absolute comparison.
For [variance controls](audit/gas-stein/README.md), check block means and
held-out whole chains. Lower variance on individual draws disappeared at
longer block sizes here. Keep the raw result and count the fitting cost.
For [floating crystals](audit/heg113/README.md) preserve uniform and ordered starts,
both kinetic estimates and lattice order. The capped kernel excludes this crystal.
Read the [trained-gas budget and handoffs](audit/trained-gas/README.md) before a large replay.
Distinguish hours per sampler from total pair time. Log the actual burn, the number of
independent kinetic evaluations and any spared rows. A shared forward Laplacian with
256 packaged checks per sampler counts as accelerated evidence only.
For cached moves use the [184-electron replay](audit/incremental/README.md). Match accepted and
rejected proposals, spin sectors, wrapping, refreshes and sign crossings against fresh rebuilds.
Record the actual backend and kinetic method per sampler even if a wrapper prints an inherited
label. Compare potential and kinetic terms separately. Keep the second derivative calculation
independent. Use the two-step check only as a diagnostic. Check the [current handoff](audit/swarm/continuum-followup.md).
If a score stops early, log `failed_stage`, `n_samples` and `partial_energy_rows`. Preserve the
original pair. A partial window contributes no energy estimate.

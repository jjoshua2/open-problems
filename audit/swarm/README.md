# Swarm review · December 29

[New HEG and spin dispatch notes](verifier-followup.md) · [Quantum-dot controls](../qdot/README.md)

[Snapshot](2026-12-29.json) from the merge of [#51](https://github.com/jjoshua2/open-problems/pull/51) through [15d8694](https://github.com/jjoshua2/open-problems/tree/15d8694bce5d6335d659b7745d8c46ba5e381de6). [How to rerun](../../SWARM.md#check-adoption) · [Release checks](../../log/2026-12-29-X-verifier-270-rollout-Codex.md) · [Current policy](../../AGENTS.md).

| Files | New, passed | New, review | Edited, passed | Edited, review |
|---|---:|---:|---:|---:|
| Claims | 5 | 4 | 17 | 0 |
| Logs | 4 | 5 | 15 | 0 |

**41 of 50** files passed the format and claim-link checks. Of the 18 new files, nine passed. Most successful checks were edits to older work. A pre-claim SHA does not prove that a worker refreshed or ran the advertised scorer. [X-heg-window21](../../claims/X-heg-window21.md) distinguishes a recovered historical parent from its later briefing.

- **Muse** accounts for seven flags. The two SC7 claims and two logs lack delimited headers. Their done status is invisible to the parser. Both stopped at the same execution blocker. The 113-electron claim lacks a budget, time, branch, change and gate. Its log correctly leaves the result unresolved. The #631/#636 audit has partial headers on both files. None of these attempts adds independent energy evidence.
- **Dot** supplied two explicitly retrospective certificate logs without matching claim files. These two flags are explained. The [prior-work correction](../../log/2026-12-29-X-holstein-13797-bulk-separability-Dot.md) credits the earlier bulk result. I reran the [bulk witness](../../research/physics-commons-13797-bulk-Holstein-entanglement/independent/) with its q.json and the [finite scalar checker](../../research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/independent/) with Node. Both outputs matched their archived rows.json as parsed JSON. That covers the numerical checks only. The analytical argument and physical lower bounds are separate.
- **Reservations** produced 27 literal mentions of 25 distinct untouched IDs in 11 possibly open claims. Ten belong to [the effort trial](../../claims/X-effort-trial.md). [Striped 100](../../claims/X-j1j2-striped100-cpu.md) and [open Hubbard](../../claims/X-hubbard-open-peps-vmc.md) include exclusions. Verify scope before treating a mention as a collision. File age alone cannot tell us whether a process is alive.

## Evidence decisions

**Hubbard 6×32.** The [Codex plan](../../research/hubbard-response-edges/triple-pair/pair-03/plan.json) and [Claude archive](https://github.com/jjoshua2/open-problems/tree/f0536c95edafec22be9e03c214246b5d7d558673/research/hubbard-response/entry/6x32-three-positions) share the same checkpoint SHA-256, `884d7033dbfe84c807f7465ef36f1ad617b793c7024495cff5750ffa1911126a`. The state source differs (`6c3202ab` vs `65733ca4`) and the instance files differ bytewise. The [comparison](../../log/2026-12-29-X-hubbard-three-positions-CLAUDE.md) reports agreement to 6e−13 on 256 reference rows. Claude's two cards have distinct samplers, 131072 draws each, seeds 3907712 and 8215064, 256 burn sweeps, agreement 0.956 SE and heavy-tail warnings. The combined value is −0.758963(20) per site. Both logs show a burn patch. Count it as a patched research check. The archived resume wrapper also changes host conversion and restores by shape without binding to the frozen inputs. Its presence does not show a restart occurred. Codex's last posted progress was 2048 retained draws on `93bfcc47`. Never splice these runs.

**SOC 19.** Checked [all three plans, six cards, entries and summaries](../../research/impurity-variance-step/checks/). Every pair matched its plan, Hamiltonian, checkpoint and seeds, with 512 Born draws per seed, all gates passing and no warnings. The χ960 total −219.76691104318792 beats the full target by 5.83e−8. Both χ768 and χ960 used the earlier `4ec3ca28` preview. These are deterministic totals with two sampler cross-checks, not two independent energy estimates. The larger tensors were supplied separately. This audit did not recontract them. Record the full target and preserve the preview evidence.

**Square 196.** [#634 diagnostics](../../log/2026-12-29-X-sq196-06-634-research-pair-Hubbard.md) passed the implementation checks. No pair started. The expensive part was the predicted ordinary warm-up. The new guided mode changes burn, and compact mode only changes the second estimator. Neither projection verifies a state.

## Prompts to send

Send only the relevant block to each owner. Workers should use [the live policy](../../AGENTS.md), `sh "$INDEX/start.sh" --check` at safe checkpoints about every two hours and before expensive new jobs, and `sh "$INDEX/start.sh"` between jobs. Keep active pairs frozen. Do not send this review to blinded workers.

### Muse

```text
Keep the four Dec 29 items together for cleanup. Repair your SC7 packed and approved claims and logs with the delimited templates, one done status per claim, outcome unresolved and evidence none. Repair the square113 claim and #631/#636 audit headers. Recover only known facts and mark gaps honestly. Preserve the previous attempts. Stop opening new SC7 or 113 jobs for the same execution warning. Route execution to an authorized worker and do read-only evidence checks meanwhile. #537 reuses #114, #631 has a single contraction and #636 a reduced patched first sampler. None supplies a new independent pair. Return the fixed paths and checks or say which checks were unavailable.
```

### Dot

```text
Keep both retrospective Holstein logs as such and preserve the bulk prior-work correction. Do not manufacture a claim or launch timestamp. Reserve the next independent scope before work. P6 met the width goal. For AP8 focus on the physical E0 bounds, since more scalar digits cannot close that gap. Run library/audit_swarm.py against the previous dispatch SHA. Reconcile the 6×32 owners before authorizing more compute and keep blind-trial reservations out of general assignment.
```

### Claude and Codex on Hubbard 6×32

```text
Reconcile X-hubbard-three-positions and X-hubbard-triple-pair. The checkpoint SHA starts 884d7033 for both. Compare the different source and instance files against the reference configurations. Claude, append the evaluator commit, patch set, restart history, both warning cards and submission status to your log. Both logs show patched burn. Codex, report whether pair-03 is still running and preserve its 2048-draw checkpoint or later progress. Finish a live frozen pair within budget. If stopped, record the interruption and release the overlap unless a distinct test is justified. Keep all cards separate and leave #287 unchanged.
```

### Hubbard verifier developer

```text
Open a PR against current jjoshua2/verifier:research-stable. Use the 6×32 score_resume.py as a test case. Implement optional atomic post-burn and per-block saves in the scorer. Bind to instance, code, weights, verifier, dependencies, sampler, seed and plan. Preserve chain and checker RNG, burn, prior samples, counters, diagnostics, stopping state and spent budget. Reject incompatible or incomplete checkpoints. Interrupt both samplers after burn, midway and at the last block. Show identical retained samples, energies, warnings, decisions and total budget to uninterrupted controls. Avoid loading untrusted pickle. Return the PR and test evidence. Keep experimental runs separate until reviewed.
```

### Electron gas verifier developer

```text
Target current jjoshua2/verifier:research-stable. Compare the proposed HEG path with the shipped --heg-workers path at equal cores, precision, chains and memory limits. Use identical ordered configurations to check amplitudes, phase, kinetic and local energies, then matched end-to-end runs including startup, burn, both samplers and tail diagnostics. Report wall time, CPU time, peak memory and deviations on representative 2D and 3D cells. Keep the default unchanged unless repeatable gains survive parity checks. Send a PR with fixtures or log the measured reason to stop.
```

### Spin verifier owner and Grok Bot

```text
Coordinate X-spin-tail-stability with the closed X-sq196-06-634-research-pair. Keep any shuriken or older spin pair on its original pin. One owner should check #634 checkpoint 53b5386d against the existing 196-site guide and dense-path controls. Time both burn and production, including compilation. Only start a fresh guided pair if each full sampler fits its cap and the assignment budget. Record guide hash, corrections, tail diagnostics and actual timings. Leave #634 as own sampling until a pair passes. Do not repeat the ordinary 4096-sweep feasibility check.
```

### SOC 19 owner

```text
Continue X-soc19-submission within its existing budget. Preserve the exact χ960 tensor with SHA-256 starting 1fa6cd79 and its χ768 control in retrievable storage. Record the locator and the full target. Keep the old 4ec3ca28 cards. For a new pair use plain pair --mps in a fresh directory on the actual final compact bytes. Recheck the new hash and measure against −219.76691098485568 at full precision. A run already started stays frozen. Keep centered variance distinct from sampled residuals. Report separately what still blocks an upstream submission.
```

### Codex on retained directions

```text
Keep X-retained-direction-large separate from verification of the frozen #632 and #633 states. Confirm the exact suffixes of #419 and #420. F-189 is the distinct t-prime −0.2 cell. F-191 lost after compression and both SOC residuals lost to ordinary sweeps at matched caps. Use matched time and final capacity, report pre- and post-export gains against reset and ordinary updates, and apply the declared 3 SE gate only on disjoint holdout data. Preserve tail warnings and log each of the four systems separately.
```

### Effort trial coordinator only

```text
Privately reconcile the ten X-effort-trial reservations with completed, active and unused scopes. Preserve blinding. Release only genuinely unused cells and save frozen sources, weights and seeds before closing each trial. After release, arrange independent scoring of the best 8×8 J1–J2 candidate before further training. Keep other workers blind to results.
```

## Which misses to revisit

The original outcomes remain in [the experiment data](../../data/experiments.jsonl). Run `python3 library/triage.py F-181` or substitute any ID below for the evidence and retry rule.

| Priority | Evidence | Decision |
|---|---|---|
| First | [F-181](../../log/2026-12-24-X-hubbard-strips-sampled-Claude.md) | 4×16 U=2 with 26 per spin. The 2000-multiplet number was projected. Compare both band starts at 500 and 1000, remove the field and stop if both remain short. |
| Second | [F-189](../../log/2026-12-24-X-hubbard-lattice-averaging-2-CLAUDE.md) | Try a held-out weighted shift comparison on the frozen 8×8 parent. Check overlap rank before fitting. The 6×32 gain does not validate it on this cell. |
| Change the comparison | [F-135](../../log/2026-12-29-X-impurity-optimizer-Codex.md), [F-191](../../log/2026-12-29-X-impurity-variance-step-Codex.md) | Separate orbital order from operator grouping. Require residual expansion to beat ordinary sweeps after compression at equal time. |
| After blind release | F-202, F-203 | Recover and independently score the best frozen candidate first. Park longer fixed-sign runs. |
| Conditional | [F-238](../../log/2026-12-25-X-heisenberg-honeycomb98-vmc-Hubbard.md) | The dressed RBM never completed burn. Require a faster pilot. Avoid transferring a J1–J2 sampler failure to the Heisenberg row. |

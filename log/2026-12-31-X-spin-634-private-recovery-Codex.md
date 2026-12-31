---
item: X-spin-634-private-recovery
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Recover lost CPU pair as a separate zero-start replay on a new pinned release with private checkpoint storage
prior: X-spin-634-fast-resume-pair, X-spin-634-lazy-guide, X-spin-634-hybrid-mixing, X-verifier-six-pr-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, original attempt last confirmed at sweep 132, no recoverable private arrays
control: Reference and near-node parity passed. All guide counters matched the earlier job at sweeps 4, 68 and 132.
comparison: Last confirmed guide sweep 1348 of 4096, zero production blocks. No score, uncertainty or pair verdict recovered.
retry: Recover only the original private directory on the original host after checking locks and verdict. A separate new attempt needs persistent private storage on a long-lived machine.
outcome: unresolved
evidence: none
evaluator: jjoshua2/verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b
artifacts: audit/spin-634-private-recovery
branch: research-stable
commit: f6b0b5d874c2d1c7f3eb075d57172647de68944b
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/634
---

The [December 30 replay](../claims/X-spin-634-private-recovery.md) ran FP64 on the signed square 196
state with J2 = 0.6. It started at zero, with the original precommitted seeds. The
[earlier attempt](2026-12-30-X-spin-634-fast-resume-pair-Codex.md) stayed separate.
[Input digests](../audit/spin-634-private-recovery/entry.sha256) · [Parity](../audit/spin-634-private-recovery/preflight.log) · [Isolated check](../audit/spin-634-private-recovery/logpsi.log) · [Command](../audit/spin-634-private-recovery/run.sh) · [Plan](../audit/spin-634-private-recovery/plan.json).

| Sampler | Plan | Last confirmed state |
|---|---|---|
| First, 3324911349 | 256 ladders × 16 temperatures, 4096 guided and 16 ordinary sweeps, 65536 draws | [1348 guided sweeps](../audit/spin-634-private-recovery/warm-1348.json), 0 production blocks |
| Second, 3577431295 | Independent score of 65536 draws | No start or card recovered |

The saved summary records 5,680.03 seconds of scorer time. All 256 physical chains moved, with
182,005 changes total and at least 602 per ladder. This cannot establish production mixing or
tail quality. Across sweeps 5–1348, 4.21 seconds per sweep projects to roughly 4.80 hours
through the guide alone. Neither that figure nor the older 145-hour cold projection measures
a completed burn. CPU availability changed between intervals.

**December 31 recovery check.** The original EPYC 9V74 workspace and private job directory were
unavailable on this Xeon 8573C worker. There was no matching checkpoint in the workspace or saved files.
The JSON preserves a checksum and counters, without the random state and walkers required for a restart.
No evidence establishes when the original process ended. Do not splice samples, change CPU identity,
reroll seeds, or treat the interrupted attempt as physics evidence. The upstream submission was untouched.

If the original machine returns, inspect its process, directory lock, plan and verdict first.
Use only the original command there. Before a separate attempt, rule out any active run or result,
reserve it, and use the [private host preparation procedure](../audit/spin-634-private-recovery/README.md).

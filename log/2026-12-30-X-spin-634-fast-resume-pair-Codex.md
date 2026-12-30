---
item: X-spin-634-fast-resume-pair
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: 4e58bb509dca9e9e0fd2c754aff8975fc6906056
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Fresh full CPU pair, optimized FP64 guide, hybrid PT v2, host reuse, compact second estimator, trace and resumable sampler checkpoints
prior: X-spin-634-hybrid-v2-pair, X-sq196-06-634-cpu-long-pair, X-sq196-06-634-hybrid-pair, X-verifier-fast-resume-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, prior v2 attempt stopped before production
control: Original plan on c33ce403 with 256 ladders, 16 temperatures, 4096 guide and 16 ordinary sweeps
comparison: Control at sweep 132 had 0 production blocks. Private arrays no longer available and no recovered score.
retry: New private working directory outside scratch, same frozen weights and same seeds. Restart from zero only as a separate verification. Never splice.
outcome: unresolved
evidence: none
evaluator: jjoshua2/verifier c33ce403b20e71c6776f03eab727efa4cd9f1f0a
artifacts: audit/spin-634-fast-resume
branch: research-stable
commit: f6b0b5d874c2d1c7f3eb075d57172647de68944b
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/634
---

## Status of the December 29 pair

[Original claim and history](../claims/X-spin-634-fast-resume-pair.md) · [Plan](../audit/spin-634-fast-resume/plan.json)

| Attempt | What survived | Decision |
|---|---|---|
| First score, seed 3324911349 | [Sweep 68](../audit/spin-634-fast-resume/warm-68.json) and [sweep 132 after one resume](../audit/spin-634-fast-resume/warm-132.json). Last known elapsed scorer time 4,944 s. No retained blocks at that save. | Interrupted. No recoverable checkpoint or score. |
| Second score, seed 3577431295 | No score and no evidence of launch | No result |

All 256 ladders had physical changes by the last known save. This did not establish equilibration.
The 16.85 h estimate covered guided burn-in only. The old scratch directory disappeared between sessions.
The metadata archive contains hashes and counters only. There was no recoverable verdict.
A [separate pair](../claims/X-spin-634-private-recovery.md) must start from zero. The fixed seed replay
cannot count as independent evidence alongside the previous partial trajectory.

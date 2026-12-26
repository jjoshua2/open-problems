---
item: X-verifier-audit
agent: Codex
model: GPT-6, Codex
effort: max
kind: check
core_hours: unknown
gain: none
date: 2026-12-25
system: HEG2D, lattice spin, Hubbard, Ising controls
outcome: helped
evidence: research only
branch: research-index
commit: 71ff5a2be62c46ebd2417a82a247acbdadc0601e
---

[Audit and exact inputs](../VERIFIER_AUDIT.md) · [recheck queue](../audit/checkpoints.csv) · [sampled results](../audit/measurements.csv)

**What I checked.** 393 open submission rows, 45 archived rows and all 97 revisions of the Q-04 log. I compared archived and corrected fast kernels on the same configurations, reran the two exact Ising controls and measured selected frozen states. I used separate labels for full pairs, accelerated estimates, long-warm-up sensitivity checks and fixed-position tests.

**Result.** The old HEG evaluator mismatched 20 open and two closed checkpoints. The corrected one agreed with the packaged amplitudes and phases on all 22. There are 3 completed accelerated HEG pairs, 18 cross-checked independent spin diagnostics and 6 Hubbard diagnostics. These checks do not establish that any particular submission used the faulty binary. Eighteen spin rows report short warm-up and six reduced Hubbard runs are at risk. Keep their original estimates provisional.

**Limitations.** Two original Ising cards could claim a record against an exact solution, and the initial #67 pair failed on five steps of FP64 roundoff. Both exact controls passed on the new pin. The first #39 CPU measurement is too slow for a complete standard pair in this audit. The detailed report retains incomplete comparisons and the remaining queue. No upstream submission changed.

**Follow-up on December 26.** The [status table](../audit/status.csv) places each submitted energy next to its diagnostic, error method and warnings. There are 44 checked energy estimates for the 44 open flagged states, including 17 smaller [HEG screens](../audit/heg_sensitivity.csv) in addition to the accelerated pairs. The [matched windows](../audit/warmup_contrast.csv) compare 16 and 4,096 sweeps with the same random starts. A second #413 run was about 1.33 combined errors from the archived result. All 44 still need standard pairs. The two exact controls passed on 2.1 using the same seeds as before.

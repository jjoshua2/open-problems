---
item: X-verifier-memory-recovery
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T18:50Z
branch: research-stable
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: Research verifier recovery and CPU closing gates for electron gas and lattice jobs
method: Integrate draft tests 30 and closing memory controls 31. Check yield of memory estimates, fallback, ordering, restart equivalence and evidence
prior: X-verifier-six-pr-integration, X-verifier-cpu-deadlines, X-verifier-closing-memory, X-heg184-closing-memory
baseline: research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b, drafts ce2751ad and 02ff2c1d
change: Check the two heads together, exercise memory pressure and correct reproducible issues in the fork before any new pin
gate: Preserve every intended row and gate, require agreement with unsplit controls, record skipped and interrupted tests. No physics result.
budget: Up to 5 CPU hours of bounded synthetic tests including isolation and CLI. No 184 or 229 sampling.
---

The separate 184-electron replay and the 229-electron measurements belong to other workers. This is a release check only.

**December 30.** Merged [#31](https://github.com/jjoshua2/verifier/pull/31) as
[81df3c6b](https://github.com/jjoshua2/verifier/commit/81df3c6ba45c1642684258c5488d1c9d6d7d0c59).
The integration tree used 02ff2c1d with only the three test overrides from ce2751ad.
The 24 memory and worker checks and all seven gas and molecule controls passed. Five simulated
memory budgets selected 1, 1, 1, 2 and 4 workers with identical output, including the final partial chunk.
See the [test inventory](../audit/verifier-memory-recovery/checks.json),
[worker probe](../audit/verifier-memory-recovery/check_workers.py) and [output](../audit/verifier-memory-recovery/workers.json).
The [archived 184-electron replay](../log/2026-12-30-X-heg184-closing-memory-Codex.md) is a separate diagnostic.
The source tree matched the reviewed GitHub blobs. The launcher verified the bundle and all seven launcher tests passed.
No upstream or impurity pin change.

All three changed restart cases of [#30](https://github.com/jjoshua2/verifier/pull/30) passed, including a new process
after hybrid sampler loss. The first Linux isolation score reached 4,096 warm-up sweeps and 16,384 draws.
The paired control is running. The separate CLI fixture uses its original deadline.

[PR 32](https://github.com/jjoshua2/verifier/pull/32) handles allocation failures after the estimate.
Five injected failures reproduced on #31. The revised tests passed on the follow-up including
a discontinuous path, unrelated errors and unchanged gates on a partial five-electron score.
This code remains outside the release.

**December 30, 19:27 UTC.** [#30](https://github.com/jjoshua2/verifier/pull/30) merged at
[986670bb](https://github.com/jjoshua2/verifier/commit/986670bb285847f33a3fe917b9f64bea7a374723).
The original test finished both the isolated and in-process paths in 2,170 seconds overall.
All four changed cases passed. The combined tree matched all 639 reviewed files. Only the revision
and manifest changed in the bundle after #31. Launcher checks passed again, 7 of 7. The separate
unmodified CLI test is in progress. A timer on that test would leave its own result unresolved.

The full HEG kernel suite, worker checks and padding test added 87 passing cases to 58 earlier
cases on #32. Distinct total 145. All 35 cases in the separate [combined run](../audit/spin-634-pivot-scan/checks.json)
passed with the first #34 commit. The additional drafts remain separate from the pin.

**Closed December 30.** [Integration, fault tests and CLI retry](../log/2026-12-30-X-verifier-memory-recovery-Codex.md). Research pin 986670bb includes #30 and #31. The separate timing test in [#35](https://github.com/jjoshua2/verifier/pull/35) kept the original full-count assertions. No production time limit changed.

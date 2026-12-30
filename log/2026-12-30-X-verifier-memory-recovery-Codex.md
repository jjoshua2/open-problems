---
item: X-verifier-memory-recovery
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: Research verifier recovery and CPU closing gates for electron gas and lattice jobs
method: Integrate draft tests 30 and closing memory controls 31. Check yield of memory estimates, fallback, ordering, restart equivalence and evidence
prior: X-verifier-six-pr-integration, X-verifier-cpu-deadlines, X-verifier-closing-memory, X-heg184-closing-memory
baseline: research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b, drafts ce2751ad and 02ff2c1d
control: Matched all 639 files of the merged #30 and #31 release. All 31 gas, worker and chemistry controls and all four affected regressions passed. The unchanged CLI fixture stopped short on seed 5
comparison: Reproduced five late allocation failures before the retry in #32. The amended runtime passed 145 distinct cases. CLI #35 reached the full counts on both seeds and combined successfully
retry: Monitor the full gas run separately. Keep experimental PRs outside the pin pending review. Do not retry or splice any scores based on this synthetic test
outcome: helped
evidence: diagnostic
evaluator: 986670bb285847f33a3fe917b9f64bea7a374723 in jjoshua2/verifier plus the separate heads recorded below
artifacts: audit/verifier-memory-recovery
branch: research-stable
commit: 986670bb285847f33a3fe917b9f64bea7a374723
pr: https://github.com/jjoshua2/verifier/pull/31
---

## CPU reliability and recovery checks

[Claim](../claims/X-verifier-memory-recovery.md) · [Commands, results, warnings and versions](../audit/verifier-memory-recovery/checks.json) · [Worker model](../audit/verifier-memory-recovery/check_workers.py) · [Worker results](../audit/verifier-memory-recovery/workers.json)

**Merged and pinned.** The [CPU memory change](https://github.com/jjoshua2/verifier/pull/31) was merged
as [81df3c6b](https://github.com/jjoshua2/verifier/commit/81df3c6ba45c1642684258c5488d1c9d6d7d0c59). The [test update](https://github.com/jjoshua2/verifier/pull/30)
then merged as [986670bb](https://github.com/jjoshua2/verifier/commit/986670bb285847f33a3fe917b9f64bea7a374723).
All 639 committed files matched the tested combination. No GitHub checks were registered on these heads.
The refreshed [index](https://github.com/jjoshua2/open-problems/commit/0cde0ba537ddc72dcdbdc705fd3c4042b0ebcb50)
contains the reviewed runtime, revision and checksums. Seven launcher tests and the offline pin check passed on both updates.
Leave live commands on their starting snapshot. Upstream and impurity rehearsal pins are unchanged.

| Attempt | Evidence | Decision |
|---|---|---|
| #31 plus three test files from #30, gas | 24 row batch, worker and closing tests plus seven gas, continuity, crowding and hydrogen controls passed | Splits preserve complete ordered output. See also the [independent 184-electron replay](2026-12-30-X-heg184-closing-memory-Codex.md) |
| Molecular CPU worker budgets | Five free-memory values including unknown and zero. The model chose 1, 1, 1, 2 and 4 workers, preserving every value | Passed |
| #30 restart comparisons | Three passed on both samplers and a fresh hybrid process. The tests check the deliberate metadata differences before comparing results | Passed |
| Linux isolation fixture | 2,170 s for both arms. Isolated card after 4,096 burn sweeps and 16,384 samples, status warn. The intentional in-process control differed as required | Passed both sets of assertions |
| [#32](https://github.com/jjoshua2/verifier/pull/32) before fix | Five of six selected tests failed under injected memory pressure. The other was a negative control | Late CPU allocation failures can still discard an entire sampled job |
| Prototype then [revised retry](https://github.com/jjoshua2/verifier/commit/ebe3db938ebb3f74213d48f4cf0104d44b7f7aa1) | Prototype 44 passed. Final 58 plus 87 distinct cases, including the full kernel file. Five-electron 4,096-sample partial control preserved energy, uncertainty and gate decisions. A discontinuous path still failed | Ready for review. A hard OS kill still cannot be recovered |
| Integration with the first #34 revision | [35 passed](../audit/spin-634-pivot-scan/checks.json) with #30 through #34, including restart, path and 108-site controls | Separate experiment |
| Unmodified CLI, seed 5 | Full 4,096 burn sweeps but only 28,672 of 65,536 samples inside 0.2 h. The original assertion rejected the screen after 741 s test elapsed. XLA emitted CPU cache feature warnings | No seed 6 or combine. Kept failure |
| [#35](https://github.com/jjoshua2/verifier/pull/35) CLI, seed 5 | 1364.4 s, status pass, stop budget. 4,096 sweeps, 65,536 samples | Passed |
| #35 CLI, seed 6 and combine | 1375.5 s, status pass, stop budget. 4,096 sweeps, 65,536 samples. Original combination and no-record assertions passed | Test-only allowance raised to 0.5 h per score, persistent JAX cache disabled on rerun |

The last two measurements use the same first sampler on a synthetic 16-site RBM.
They test the CLI. Verified pairs require independent samplers. This check supplies no new physics result,
independent 229-electron score, hardware-independent memory guarantee or change to the live #634 pair.
The pin includes #30 and #31 only among these changes.

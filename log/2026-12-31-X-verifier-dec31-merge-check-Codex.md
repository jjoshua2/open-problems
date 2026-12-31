---
item: X-verifier-dec31-merge-check
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: 38e28cd075929d8ae3f352027a8105283f3618b3
system: Verifier merge checks on research-stable after 32, 33 and 34
method: Validate fork PR 54 and the 57 to 56 to 52 stack together on the live base. Check end-to-end interrupted pair with the original CLI, then compare reviewed and merged Git trees.
prior: X-verifier-dec31-integration, X-heg56-replay-integrity, X-verifier-dec31-release-audit
baseline: Fork 3962a3ac84a16ea6cb38d3e207d713fa1e31e740, shared research snapshot 986670bb285847f33a3fe917b9f64bea7a374723
control: Uninterrupted and interrupted versions of the same full ordinary HEG pair. A separate compiled HEG trajectory supplied saves after both production blocks.
comparison: The first card and log stayed byte-identical through recovery. All card fields except clocks and restart history matched the control. No physics gain inferred.
retry: Repeat both controls on changes to saving, sampler selection or score assembly. Resolve the independent release audit before moving the shared pin.
outcome: helped
evidence: diagnostic
evaluator: Local test commit 453b2c0ee39b244030b77b5978bb6aed1bbed7f5 with the identical Git tree to research-stable 1bf0d6e6b5d6f5199e79c405b09b2e8c24070403
artifacts: audit/verifier-dec31-merge-check
branch: research-stable
commit: 1bf0d6e6b5d6f5199e79c405b09b2e8c24070403
pr: https://github.com/jjoshua2/verifier/pull/54
---

## Merge decisions

[Research-stable at 1bf0d6e6](https://github.com/jjoshua2/verifier/commit/1bf0d6e6b5d6f5199e79c405b09b2e8c24070403) contains all seven reviewed changes.
The local test merge applied #54 first. GitHub applied it last. Both have tree
`8d4804c50168097cd3ff399a8723542f64dec4be`. The [test manifest](../audit/verifier-dec31-merge-check/checks.json)
records the pull request heads, merge commits, test selections, warnings, versions and hashes.

| Changes | Decision and evidence |
|---|---|
| [#32](https://github.com/jjoshua2/verifier/pull/32), [#33](https://github.com/jjoshua2/verifier/pull/33), [#34](https://github.com/jjoshua2/verifier/pull/34) | Already merged at the start of this check. The [earlier integration](2026-12-31-X-verifier-dec31-integration-Codex.md) covers allocation retries and signed spin-guide indexing at 108 and 196 sites. |
| [#57](https://github.com/jjoshua2/verifier/pull/57) into [#56](https://github.com/jjoshua2/verifier/pull/56) into [#52](https://github.com/jjoshua2/verifier/pull/52) | Merged in parallel. Recovery keeps a rejected kernel disabled, binds the residual option, checks stored energy and movement evidence and preserves unavailable diagnostics. 74 tests passed, including forced fallback, malformed saves and repeated stops in both dimensions. |
| [#54](https://github.com/jjoshua2/verifier/pull/54) | Merged after 98 checks passed. Both Bose–Hubbard estimators use the boundary sign. The audit requires the occupation limit, and the claim rule blocks a comparison against a different core-polarization Hamiltonian. |
| [#35](https://github.com/jjoshua2/verifier/pull/35) | Closed as superseded. [d3aa1786](https://github.com/jjoshua2/verifier/commit/d3aa178629a789778188767bf1e4b97fd041adb9) already retains two seeds and assertions with a 0.7-hour cap and 3,000-second timeout. This draft would shorten both. |

The two pytest groups above emitted six JAX deprecation warnings. A separate compiled recovery
test passed. All seven launcher tests passed in an isolated index copy synced to the merged commit.
No running pair, historical score, submission or shared runtime changed.

## Recovery controls

The [full CLI control](../audit/verifier-dec31-merge-check/pair_control.py) ran two copies of the same synthetic periodic
two-electron 3D gas. Each used 128 chains, eight moves per sample, one worker and FP64 on a Xeon
Platinum 8573C. The all-electron sampler used seed 5 and 2,000 burn moves. The single-electron
sampler used seed 6 and 4,000 burn moves. Each retained 65,536 samples. The test forced saving
at every opportunity.

| Trial | Observation |
|---|---|
| Uninterrupted | Both samplers completed. The pair exited zero and passed with a crowded-start warning on each card because the diagnostic requires at least three electrons. |
| Interrupted | Sent SIGKILL to the test process group after block 1 of the second sampler (4,096 draws). The first score was complete. The second had no verdict. |
| Resumed | Repeated the same command and directory. The first card and log kept their original SHA-256 values. The second reported one restart at burn 4,000 and block 1. Both cards matched the control after excluding `wall_s`, `share_of_run` and the separately asserted `resumed_at`. The summary matched. Both warnings remained. |
| Compiled trajectory | [18-electron 2D control](../audit/verifier-dec31-merge-check/compiled_control.py), 9 + 9 spins, seed 23, 16 chains, 100 burn moves and 256 draws. Restored after 128 and 256 draws. Local energy arrays, kinetic terms, acceptance, gate inputs, repeat check, kernel report and nonempty residual sums agreed exactly. The largest energy difference between kernel and packaged code was below 2.23 × 10⁻¹⁵ on ten checked rows. This short trajectory exercises the collector only. |

[Original CLI products](../audit/verifier-dec31-merge-check/pair_evidence.json) preserve the exact UTF-8 text and SHA-256
of each plan, card, entry, summary and log under `whole` and `cut`. These synthetic fixtures test
reproducibility under interruption. They do not measure a real state's mixing, speedup or energy.
Private checkpoints are excluded.

## Reproduce

With the merged verifier as the working directory, set `INDEX` to this index checkout and
`WORK` to a new, unused directory path. The full control starts and interrupts its own subprocesses
on Linux. The manifest lists the exact selectors for the other two pytest groups.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_ENABLE_X64=true
export OMP_WAIT_POLICY=PASSIVE PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
python -m pytest -v -s "$INDEX/audit/verifier-dec31-merge-check/compiled_control.py"
python "$INDEX/audit/verifier-dec31-merge-check/pair_control.py" "$PWD" "$WORK"
```

## Shared release

Keep [986670bb](https://github.com/jjoshua2/verifier/commit/986670bb285847f33a3fe917b9f64bea7a374723) for reproducibility
while the [release audit](../claims/X-verifier-dec31-release-audit.md) proceeds. The existing bundle
lacks gas recovery. Two independent checks still need attention on both revisions. The
[twist test](https://github.com/jjoshua2/verifier/blob/1bf0d6e6b5d6f5199e79c405b09b2e8c24070403/qrec_verify/continuum.py#L403-L412)
translates electron 0 only, leaving the second spin species unchecked when both are present.
The [large-basis kernel comparison](https://github.com/jjoshua2/verifier/blob/1bf0d6e6b5d6f5199e79c405b09b2e8c24070403/qrec_verify/chem_large.py#L405-L416)
can report a skip with a passing flag above one million connections. Require independent evidence
for those cases before relying on the affected checks. Preserve each existing pair's exact revision.

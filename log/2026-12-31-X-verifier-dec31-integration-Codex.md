---
item: X-verifier-dec31-integration
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: e3a41c019473b4af72e1a376d1725232f72f21de
system: Research verifier integration and restart integrity for lattice, atom and electron-gas calculations
method: Exercise the pending improvements together with the ten merges since the index snapshot and check interrupted-run recovery
prior: X-verifier-memory-recovery, X-verifier-review-dec31pm-muse, X-verifier-breadth, X-spin-634-private-recovery
baseline: index pin 986670bb285847f33a3fe917b9f64bea7a374723 and research-stable 21538b3b448bdaaf88dddfa016e598acd9b37823
control: On #52 a rejected fast kernel was retried after ordinary progress had been saved. The audit raised on malformed block counts. Probe settings could also change at restart.
comparison: On the patched stack the ordinary sampler continued from block 1 with one kernel selection. Energy, uncertainty, sample count and gate values matched uninterrupted ordinary sampling. No physical gain claim.
retry: Run the long process-kill pair and broader release suite on the final supported head with enough memory before a shared release. Keep the existing index scorer for active work.
outcome: helped
evidence: diagnostic
evaluator: Local test merges on 21538b3b448bdaaf88dddfa016e598acd9b37823 and the #56 follow-up. Git tree IDs and test selections are in checks.json.
artifacts: audit/verifier-dec31-integration/checks.json and audit/spin-634-private-recovery/stage-check.json
branch: research-heg-restart-route-20261231
commit: a840fbd600958fdce613a57d218aa869bd975331
pr: https://github.com/jjoshua2/verifier/pull/56
---

## Decision

Keep the shared research pin at [986670bb](https://github.com/jjoshua2/verifier/commit/986670bb285847f33a3fe917b9f64bea7a374723).
The fork has ten more merges, including changes in the spacing of the second spin sampler and new
physical models. A new pin also needs a release review of those changes. No existing pair can move
to another build. These are local checks without a new score or submission.

| Verifier changes | Assessment on December 31 |
|---|---|
| [#32](https://github.com/jjoshua2/verifier/pull/32) | Recommended. The allocation retry preserved row order and the final physics gates in the forced split test. It cannot recover a process killed by the operating system. |
| [#33](https://github.com/jjoshua2/verifier/pull/33) and [#34](https://github.com/jjoshua2/verifier/pull/34) | Recommended together. The guide has matching pitch and indexing at 108 and 196 sites. Tests covered pivots, dense paths, repeated use, both samplers and checkpointed traces. No new timing claim. |
| [#35](https://github.com/jjoshua2/verifier/pull/35) | Superseded by [d3aa1786](https://github.com/jjoshua2/verifier/commit/d3aa178629a789778188767bf1e4b97fd041adb9). Keep the existing 0.7-hour and 3,000-second limits. |
| [#52](https://github.com/jjoshua2/verifier/pull/52) with [#56](https://github.com/jjoshua2/verifier/pull/56) | Hold #52 alone. Integrate the route and identity guards into it and repeat the slow recovery checks before release. |
| [#54](https://github.com/jjoshua2/verifier/pull/54) | Worth incorporating. The antiperiodic Bose-Hubbard boundary sign was missing from both estimators. Tests also check occupation evidence and prevent comparison to an energy for a different core-polarization Hamiltonian. |

## Reproduction

The [test record](../audit/verifier-dec31-integration/checks.json) has the exact commits, local tree IDs,
selectors and case names. Starting from the base, merge #32, #33, #34, #52, then #54. Merge the listed
#56 commit on top. Use a clean checkout with the verifier requirements for tests, MPS and chemistry,
JAX x64, one OpenMP and one BLAS thread. Execute the groups separately with
`python -m pytest -v --tb=short -ra` and the corresponding selectors. Set `INDEX` to the research-index
checkout. Split the groups on memory-constrained machines. The first round used the initial #56 patch. The second patch changes only CLI checkpoint identity and test code. The final CLI group
rechecked that change and the fast guards. Both short trajectory checks ran again on the final tree,
including equality of populated residual accumulators. The Git tree after merging the published
#56 head matched the locally tested tree exactly. Counts below exclude duplicate cases, abandoned batches
and the deliberate failures on the old build.

**341 distinct pytest cases passed** across the patched builds. The 80 catalogued boson instances,
spin evidence and mixing diagnostics, short restart equivalence, closing memory controls and audit checks
are included. Separately all seven launcher tests passed on a disposable bundle. The atom and
Bose-Hubbard instance-file commands loaded in that bundle. The live index bundle stayed unchanged.

**Failure controls and fixes**

1. Force the compiled two-dimensional pair kernel to pass the start check and then disagree in production.
   Interrupt after one ordinary fallback block. On #52 the second call selected the rejected kernel again
   and lost the restart history. With the fix, the card kept the reason and spent time and resumed at burn
   300, block 1. The compiled kernel was selected only once. The 256-draw test matched the uninterrupted
   ordinary control. This was an injected interruption after a real save.
2. Passing null, text or a list as a block count raised an exception in both gas and lattice audits.
   Validate its type before arithmetic. The old regression set gave 7 failures and 8 passes including
   the fallback test. After the fix all 25 cases including additional malformed histories passed.
   Invalid saves were checked for unchanged bytes.
3. The [automated review](https://github.com/jjoshua2/verifier/pull/52/files) also flagged the residual
   probe. Switching it on or off was accepted in all four combinations with ordinary and automatic mode.
   The CLI now refuses each with code 4 before state loading, without rewriting the file.
4. [Two short trajectory tests](../audit/verifier-dec31-integration/gas_boundaries.py) use five electrons
   on the square and seven on the simple cubic cell. They interrupt after 50 moves, after burn-in,
   after one block and after the last block. Both use uniform redraws, fresh checkpoint readers
   and a wrong-seed control. Positions, both kinetic estimators, log amplitudes, movement, repeat
   history, energy arrays, residual statistics and compression samples matched exactly.

**Limits.** A broad concurrent run exited 137 during Holstein after 22 passes. The smaller groups
covered all boson catalog checks and the fixes in #54. The entire expensive boson, atomic and
open-space suite did not finish. The original first automatic 4,096-sample gas replay passed.
The long unpatched second gas replay and full spin comparison were stopped to limit resource use.
No fresh full SIGKILL pair or full CLI pair completed in this review. Some cases emitted JAX
deprecation warnings. None of these timing observations estimates a production speedup.

For [#634](2026-12-31-X-spin-634-private-recovery-Codex.md), the private host was unavailable.
The [preparation check](../audit/spin-634-private-recovery/stage-check.json) rebuilt the exact signed
input using the current shared pin and exercised three refusal paths. It did not start another pair.

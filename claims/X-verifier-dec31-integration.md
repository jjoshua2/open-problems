---
item: X-verifier-dec31-integration
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-31T22:38Z
branch: research-stable
index_commit: e3a41c019473b4af72e1a376d1725232f72f21de
system: Research verifier integration and restart integrity for lattice, atom and electron-gas calculations
method: Exercise the pending improvements together with the ten merges since the index snapshot and check interrupted-run recovery
prior: X-verifier-memory-recovery, X-verifier-review-dec31pm-muse, X-verifier-breadth, X-spin-634-private-recovery
baseline: index pin 986670bb285847f33a3fe917b9f64bea7a374723 and research-stable 21538b3b448bdaaf88dddfa016e598acd9b37823
change: Test verifier PRs 32, 33, 34, 52 and 54 together, compare 35 to stable and fix reproducible defects. Check durability for interrupted pairs.
gate: Preserve all score criteria. Require equivalent restart and refusal of mismatched saves. Recommend only supported changes.
budget: Up to 6 CPU hours on synthetic and reference tests. No physics scores, new entry or reroll.
---

This extends the static review with execution across branches. Historical HEG replays and the 184-electron run belong to separate studies.

**December 31.** [Results](../log/2026-12-31-X-verifier-dec31-integration-Codex.md) and [case list](../audit/verifier-dec31-integration/checks.json). Recovery fixes are in [verifier #56](https://github.com/jjoshua2/verifier/pull/56). No release or change to existing jobs.

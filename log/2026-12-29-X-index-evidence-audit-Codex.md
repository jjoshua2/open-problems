---
item: X-index-evidence-audit
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: audit
core_hours: unknown
gain: none
date: 2026-12-29
system: Research index, sampling protocols and controlled comparisons
outcome: helped
evidence: source and submission audit only
branch: index-verifier-sources
commit: 56e3b50833f42e8a9021019e44d54133c2062a48
---

The commit above is the starting snapshot. The [audit](../audit/budget/README.md) records the dispositions of the original 32 flags and a separate check of 37 entry rows. All entry energies and uncertainties matched their pinned submission metadata. The protocol counts refer to reported methods. I ran no state and changed no upstream PR.

I also checked E-209 (no score), E-270 and E-279 (later reused or extended) and E-330 (second seed completed). The [nine failure reviews](../TRIAGE.md#second-pass-reviews) retain the old IDs. For the unsubmitted 14+14 Hubbard fit the map now uses the reduced check. F-227 retains both estimates.

Use the unchanged December 28 leaderboard snapshot when comparing the map before and after this audit. The map reclassified local evidence on 25 entered cells. Entry and official counts are unchanged. The change does not imply 25 failed measurements. Remaining legacy descriptions still need individual review. Run `python3 library/triage.py --audit` to see them and to catch later log edits.

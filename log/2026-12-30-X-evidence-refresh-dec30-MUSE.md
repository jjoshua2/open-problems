---
item: X-evidence-refresh-dec30-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-30
index_commit: 362271e2abdf49058b1298b6960b87b1fafcfa48
system: open-problems PR queue #595-660 and verifier PRs (evidence audit, no cell)
method: API evidence audit, latest AGENTS start.sh --check equivalent, pins 2.10.0
prior: Dec30 audits #595-636 v2.10, #617-657; no duplicate sc7/square113
baseline: research-index 362271e2abdf49058b1298b6960b87b1fafcfa48; research-stable 2.10.0 986670bb285847f33a3fe917b9f64bea7a374723; upstream pin 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be (v1.14.3); verifier main d3af78f v1.14.4
control: API state checked 2026-12-30T21:57Z; no execution
comparison: queue state only, no energy
retry: recheck after maintainer measuring batch or pin change; execution lanes only when blocker changes
outcome: mixed
evidence: audit
evaluator: none, no run; pins recorded above
artifacts: ~/workspace/qmbl-evidence-refresh-dec30-muse/log-entry.md
branch: research-index
commit: claim 5a76599dc533abd328965f6894d2de5fd683758b
pr: none
---

**Question and conditions.** Latest AGENTS: check updates before expensive job / ~2h, start.sh --check, defer pin changes to next independent run, record verify.py --pins. API equivalent used; no cloned code run, no duplicate sc7/square113.

**Attempts / checks.**
- Pins: research-stable 2.10.0 revision moved 248067cf -> 986670bb285847f33a3fe917b9f64bea7a374723; upstream pin still 83528b6f v1.14.3 despite verifier main v1.14.4 d3af78f.
- Open-problems highest PR #660. Merged in #595-660: maintainer #614-616, #637-639, #655 (44/333/495), #658 (49/328-332/454/456). All other #595-613, #617-636, #640-654, #656-657, #659-660 open/unmeasured. #626 updated Dec30, original score unsupported per prior audit.
- New since Dec29 evening: #659 pyrochlore-64 cubic, #660 pyrochlore-432, both open jjoshua2.
- Verifier PRs open: #20 tzerweck v1.14.5 tilted square (refuses square50), jjoshua2 #3/#4/#6/#8/#10/#11/#13-#17 unchanged; #19 v1.14.4 merged. #8/#11 conflicting per prior audit.

**Decision.** 11 verified records stand. Nothing else official/pair-complete retroactively under 2.10. Next: maintainer measuring queue; fresh --plain pair for standard evidence where needed.

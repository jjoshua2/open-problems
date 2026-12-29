---
item: X-rounds-float-audit
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T19:07Z
branch: gas64
index_commit: 869879e7e9a7a41328384bb24c2410ca4616d060
system: HEG2D square 21,69,113 and HEG3D bcc 64 saved rounds states plus historical gas decisions
method: Retrospective dependency audit and paired old vs patched float precision replay
prior: X-heg-113-contact, E-428, PR 62
baseline: Double local energies at identical positions, archived rounds feb32fbd
change: Only change float build flags against merged 5e30150a. Trace historical failed ideas back to actual decision metric
gate: Flag disagreements over 1 microHa/e, sign errors and resolved rank reversals. Missing builds remain unknown
budget: Up to 64 independent probes per checkpoint on seven frozen states, no new row fits or production overlaps
---

Screen the dependency, preserve historical evidence grades and distinguish rescore from retrain.

[Audit](../log/2026-12-29-X-rounds-float-audit-Codex.md) and [replay](../audit/heg113/PRECISION.md). No score change.

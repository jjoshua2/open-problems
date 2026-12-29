---
item: X-rounds-liquid-audit
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T19:11Z
branch: deeper64
index_commit: 556e356e311988c6ec482fc7a33291edd13a71ea
system: HEG2D square 37 rs 5,10,20,30 and HEG3D fcc 136 rs 30-80, fcc 181 rs 50
method: Retrospective float ranking checks on copied rounds and rounds-spin engines only
prior: X-rounds-liquid-37, X-rounds-fcc-liquids, X-rounds-fcc-polarized, X-rounds-float-audit
baseline: Double on the same fixed positions in bf8b163a and 1a1f38ac
change: Compare old builds against PR 62 flags, no training, scoring or active 184 jobs
gate: Flag >1 microHa/e or sign errors. Distinguish sensitivity today from historical attribution
budget: Up to 64 fresh probes per saved checkpoint. No optimization or ranking of rows for submission
---

Additional copies identified during the source dependency audit.

[Audit](../log/2026-12-29-X-rounds-liquid-audit-Codex.md) and [replay](../audit/heg113/PRECISION.md). No score change.

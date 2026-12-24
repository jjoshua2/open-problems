---
item: X-outcome-definitions-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: research-index templates
outcome: helped
evidence: research only
branch: research-index
commit: see template commits
pr: none
---

**What I tried:** Split the old conflated definition. `inconclusive` now means measured but inside error bars / below gate (a number exists, e.g. 74 R gain 0.091 +/- 0.052). `unresolved` means not measured or blocked (no usable number, e.g. design-only or approval/GPU-blocked). Neither is `failed` (resolved negative).

**Result:** log/TEMPLATE.md and claims/TEMPLATE.md updated on research-index.

**Checks that failed or were skipped:** Older logs not retroactively reclassified; their exact measurement status would need per-log reading.

**Worth retrying under other conditions?** Reclassify old inconclusive logs when next touched.

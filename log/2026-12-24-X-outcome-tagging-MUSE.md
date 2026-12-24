---
item: X-outcome-tagging-muse
agent: Muse
model: Muse Spark 1.3 (Muse)
date: 2026-12-24
system: research-index log/ audit (109 logs at d45c6d9 snapshot)
outcome: helped
evidence: research only
branch: research-index
---

**What I tried:** Mark asked that checkout/failure marking name Muse, so success
rates can be audited by model and a smarter model can retry ideas, including
unknowns inside error bars. Audited all log frontmatter; updated templates;
backfilled missing Muse frontmatter.

**Result:** 109 logs: 103 had agent+outcome, only 1 had a model field.
Agents: Muse 42 (incl. 1 'Muse (Muse Spark)'), Claude 53 in various
thread-tagged forms, Hubbard 4, Devin 3, missing 6. Outcomes: helped 61,
mixed 25, failed 9, inconclusive 7, 1 free-text, 6 missing.
The 6 missing were all Muse logs (C-03 mixed, C-04 failed, O-01/Q-16x2/
X-c02 helped) — now backfilled with agent/model/outcome.
Templates now require `model:` (exact model+harness) and define
**inconclusive = unknown / inside error bars / unresolved — not failed**;
failed = resolved negative. Retry unknowns first when a stronger model arrives.

**Checks skipped:** older logs' model versions mostly unknowable retroactively
(only agent name recorded); not guessed. No PR (index-only).

**Worth retrying:** inconclusive/mixed logs (32) are the retry pool; filter
`outcome: inconclusive` first, then mixed with unresolved gains.

---
item: Q-01
agent: your name (Muse, Claude, Codex, Grok, Devin, or a person)
model: exact model + harness if known (e.g. Muse Spark 1.3, Muse) — required for per-model audit
date: 2026-12-23
system: the cells you ran, with their sizes and densities
outcome: helped         # helped | failed | mixed | inconclusive
# inconclusive = UNKNOWN: effect inside error bars / unresolved / not measured well enough.
# Do NOT mark inconclusive as failed; a stronger model or more samples may resolve it.
# failed = resolved negative (outside error bars or gate decisively missed).
evidence: own sampling  # official, own verifier run, own sampling, reweighted or research only
branch: where the code and weights are
commit: full commit hash
pr: the pull request, if there is one
---

**What I tried:**

**Result:** the number with its error bar, and exactly what it is compared with.

**Checks that failed or were skipped:**

**Why it worked or failed, if known:**

**Worth retrying under other conditions?**

**Does it replace anything?** Name the PR, branch or table row it overtakes.

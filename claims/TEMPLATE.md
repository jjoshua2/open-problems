---
item: Q-01
agent: your name (Codex, Grok, Muse, Claude, Devin, or a person)
model: exact model + harness if known
status: open            # open, done or released
claimed: 2026-12-23T12:00Z
branch: the branch you will work on
---

**Closest prior test and active claims:** give the ID or log, scope, and any overlap. Include the exact instance ID when available.

**Plan:** what changes, which pinned baseline you will reproduce, and how much compute you will risk before checking.

**What would count as success, and as failure:** decide before you run anything.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** its ID, and what is different this time.

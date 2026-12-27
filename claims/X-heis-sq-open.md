---
item: X-heis-sq-open
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T04:00Z
branch: hubbard-x-heis-sq-open-20261226
---

**Plan:** Untouched open-boundary square Heisenberg rows Heisenberg/square_{900,1296,1600,1936,2116,2500,2704}_O (arXiv:2605.13807 minGRU). Marshall sign + open-boundary spin Jastrow (bulk + edge/corner) + 1-2 exact Lanczos steps, O(N) C++ VMC/SR, transfer from 30x30.

**What would count as success, and as failure:** Success: per-site S.S energy below the listed value by > 3 SE on 2+ independent seeds, Hill > 2.2, no frozen chains, and a research-stable 2.6 probe/logpsi-check/score agreeing. Failure: optimized state stays above the listed value or fails the Hill/tail checks.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry; no prior claim or log mentions these rows (checked fork research-index b75d389e).

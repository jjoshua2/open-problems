---
item: X-refit-hchain4-r10-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-26T17:30Z
branch: muse-hchain4-r10-verifier-20261226
---

**Plan:** Metadata-first tiered verifier confirmation of PR #235 Hchain/chain_4_O_R10_none (own sampling only, no full verifier). Pre-screen smoothness/compression/export, run official verifier score; margin is thin (~4.33 uHa/atom), so run --second / different seed per tiered rule. If qualified and below listed, open a NEW PR superseding #235; do not push to #235.

**What would count as success, and as failure:** Success: qualified verifier energy below listed -0.4999977 Ha/atom with gates pass/warn disclosed, new PR CI validate success. Inconclusive: measured but margin inside error bars. Unresolved: verifier timeout/OOM/blocked, no usable number. Failed: verifier energy above listed outside error bars.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Prior X-q17-4-10-muse claim done; FAILED/OVERTAKEN/BACKLOG and claim names searched, no active overlap for verifier confirmation.

---
item: X-json-checkpoint-audit-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24T05:00Z
branch: x-json-checkpoint-audit-muse
---

**Plan:** Audit every open jjoshua2 upstream PR entry's metadata checkpoint_url extension via GitHub API. Q-03 found .json checkpoints make the official verifier stop before sampling (msgpack ExtraData); #95/#141 were converted to .npz. Find any remaining .json (or other non-loadable) checkpoint pins, convert/fix my own where params identical, else log exact list for owners.

**What would count as success, and as failure:** Success = complete census of open PR checkpoint formats with counts, and any remaining .json pins either fixed (same params, CI pass) or named with owner/PR. Inconclusive = measured but ambiguous format/loadability. Unresolved = API/blocked, no census. Failed = census shows defect class is widespread and unfixable here.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** No retry. Searched FAILED/OVERTAKEN/log/claims and library INDEX (checkpoint) first; Q-03 log is the source of the defect, no census claim exists. Library find replicated by INDEX text search because cloned index tripped execution-risk check; pushes via GitHub API, no cloned code run.

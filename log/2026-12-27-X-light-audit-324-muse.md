---
item: X-light-audit-324-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Hchain/chain_30_O_R2.8_none (PR #324)
outcome: unresolved
evidence: research only
branch: research-index
commit: b4026d8b36152c1fea0666b3c2bfe0409d93877c
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/324
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`), paired with unchanged upstream QMBL v1.14.3 (`83528b6`).
Claimed `X-light-audit-324-muse` first (`b4026d8`), then matched PR #324
head/metadata/checkpoint and searched open PRs on the same instance.
README/BACKLOG/FAILED/OVERTAKEN/library INDEX checked by text, no overlap
for #324 / chain_30. (#528/#529 are maintainer PRs; #325/#326 already
audited, so this refill took #324, the next unaudited open entry descending.)

**Result:** PR #324 is open/mergeable, head `449ea3f` verified unchanged,
CI validate SUCCESS; checkpoint `c81fa60e...` downloaded and SHA-256
verified against metadata (hash only, not loaded; file deleted after
hashing). Entry **-0.5380390 +- 0.0000402 Ha/atom**, ~1,713 uHa/atom below
listed variational -0.536326 (LR-DMC projected reference -0.538208 is
lower), sole open entry on the cell. Quoted energy pools (inverse
variance, 18,432 samples) own sampler -0.538011 +- 0.000052 (10,240
samples, Gaussian moves + up-down exchanges) with one reduced
verifier-code run -0.538083 +- 0.000064 (qrec_verify v1.14.3
molecule.evaluate via verify.py, QMBL_ISOLATE=0 disclosed, 32 chains x 256
records = 8,192 samples, warn/qualified, rhat max 1.0467 / ess / modes
warn, physics gates pass incl. kinetic_paths/compression); second sampler
and full-budget (2^20) run explicitly not made, only logpsi-check passes.
Not a standard unmodified first+second pair or upstream score. No new PR;
#324 untouched.

**Checks that failed or were skipped:** No measurement (light lane).
Retry: tiered reduced upstream score + `--second`, or full 2.6.2 pair +
`--upstream pair` on a larger host/GPU (30-atom chain; full budget stated
not to fit 4-core CPU), NEW PR only, needs cloned-code approval naming
pin/operation.

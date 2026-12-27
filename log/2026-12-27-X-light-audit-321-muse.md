---
item: X-light-audit-321-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Hchain/chain_30_O_R1.8_none (PR #321)
outcome: unresolved
evidence: research only
branch: research-index
commit: 843f0a371fd84e475027d90c7deec8c154b1de83
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/321
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`), paired with unchanged upstream QMBL v1.14.3 (`83528b6`).
Claimed `X-light-audit-321-muse` first (`843f0a3`), then matched PR #321
head/metadata/checkpoint and searched open PRs on the same instance.
README/BACKLOG/FAILED/OVERTAKEN/library INDEX checked by text, no overlap
for #321 / chain_30 R1.8; no prior light-audit-321 claim/log in tree.
(Next unaudited open entry descending after #322.)

**Result:** PR #321 is open/mergeable, head `95edbdb` verified unchanged,
CI validate SUCCESS; checkpoint `6ea7f816...` downloaded and SHA-256
verified against metadata (hash only, not loaded; file deleted after
hashing). Entry **-0.5652541 +- 0.0000644 Ha/atom**, ~1,074.1 uHa/atom
below listed variational -0.564180 (LR-DMC projected reference -0.565498
is lower), sole open entry on the cell. Quoted energy pools (inverse
variance, 18,432 samples) own sampler -0.5653006 +- 0.0000877 (10,240
samples, Gaussian moves + up-down exchanges) with one reduced
verifier-code run -0.565200 +- 0.000095 (qrec_verify v1.14.3
molecule.evaluate via verify.py, QMBL_ISOLATE=0 disclosed, 32 chains x 256
records = 8,192 samples, warn/qualified, rhat max 1.0460 / ess / tails /
modes warn, physics gates pass incl. kinetic_paths/compression; that run
read an earlier file of the same state, log|psi| agreeing to 1e-13, with
kinetic_paths repeated on the entry file); second sampler and
full-budget (2^20) run explicitly not made, only logpsi-check passes.
Not a standard unmodified first+second pair or upstream score.
No new PR; #321 untouched.

**Checks that failed or were skipped:** No measurement (light lane).
Retry: tiered reduced upstream score + `--second`, or full 2.6.2 pair +
`--upstream pair` on a larger host/GPU (30-atom chain; full budget stated
not to fit 4-core CPU), NEW PR only, needs cloned-code approval naming
pin/operation.

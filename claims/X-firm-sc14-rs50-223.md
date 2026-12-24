---
item: X-firm-sc14-rs50-223
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T02:46Z
branch: submit-heg3d-sc14-rs50-o35-20261223 (upstream PR #223 head branch)
---

**Plan:** Firm the improved sc_14_P_7_7_50 state in upstream #223 (currently
-14629.82 +- 2.21 uHa/e, 4 seeds, 1.6 seed-sigma below listed -14626.3)
with 4 fresh seeds (2026122341/51/61/71), identical protocol
(64 chains, burn 800, rec 128, thin 4, step 0.08, FD/C energy every 2nd
record = 4096 configs/seed), pool all 8 seeds, update #223 in place.

**What would count as success, and as failure:** Success = pooled 8-seed
mean below listed -14626.31 with seed-SEM shrinking ~sqrt2 and no seed
outlier; update entrant/sigma/samples in #223. Failure/inconclusive =
pooled mean at/above listed or within 1 seed-SEM of it: still update #223
with the honest pooled number and mark outcome inconclusive (Muse), not
failed, unless decisively above.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; follows
X-improve-sc14-rs50-223 (done) and O-35.

Done: pooled eight seeds -14628.56 +- 1.25 uHa/e, margin 2.25 vs listed
-14626.31 (1.8 seed-sigma, inconclusive). #223 updated, CI pass.
See log/2026-12-23-X-firm-sc14-rs50-223-MUSE.md.

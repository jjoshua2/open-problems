---
item: X-refit-bcc64b-rs80-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T19:15Z
branch: muse-heg3d-refit-bcc64b-rs80-20261224
---

**Plan:** HEG3D/bcc_64_P_32_32_80 (balanced bcc 64e crystal, rs80), upstream PR #148 (Grok SJB crystal, claimed -9416.56 +- 0.65 uHa/e; Q-04 full verifier -9417.44 +- 0.23; listed variational -9399.3 uHa/e). SR-refit all 49 parameters at the cell itself starting from packaged weights, as in X-refit-bcc64b-rs90-muse (gain 5.66 +- 1.50 there) and rs100 (2.81 +- 0.68), own analytic local energy/sampler from state equations, packaged params as data only. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims and library INDEX text first; library/lib.py not run, INDEX text search replicated. No competing bcc64b rs80 refit claim; Q-04 verifier claim is done and is the baseline.

**What would count as success, and as failure:** Success: paired gain vs packaged weights >3 SE and >0.3 uHa/e on fresh direct samples, compression/crowded-start gates pass, then update PR #148 in place (own submission, Grok origin + Muse refit disclosed) with CI validate pass. Failure/inconclusive: gain inside error bars or below gate -- log tagged Muse, PR untouched.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome:** helped (Muse). Refit -9421.65 +- 1.42 uHa/e, reweighted gain 4.97 +- 0.73 / 5.74 +- 0.82, PR #148 updated in place CI pass. Log: log/2026-12-24-X-refit-bcc64b-rs80-MUSE.md.

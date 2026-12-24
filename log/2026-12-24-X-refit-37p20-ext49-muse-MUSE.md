---
item: X-refit-37p20-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_37_P_37_0_20
outcome: inconclusive
evidence: own sampling
branch: muse-heg2d-refit-37p20-ext49-20261224
pr: none
---

**What I tried:** Claimed before work (research-index 1be1437). Retry condition from X-refit-37p20-muse: add extension terms to the saturated 35-parameter capped family. 49-parameter version (u8 eta8, 8 plane-wave shells, c3 5 widths 0.8/1.2/2/3/4.5 rs x 5 angular m, per-electron cap 0.5*tanh(w/0.5)), seeded exactly from that lane's params-final (extra coefficients zero; seed re-evaluated on its confirm bank reproducing -46304.943416387665 uHa/e exactly). Own C evaluator/sampler adapted from Muse 37p30 kernel49 equations at rs=20; no cloned upstream code run, sibling params as data only. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims + library INDEX text; library/lib.py not run (cloned-code execution-risk check), INDEX text search replicated, pushes via GitHub API. Five SR rounds (64 chains x 64 direct samples, trust radii 0.05-0.1 chosen by exact reweighting), Polyak averages, fresh direct confirmation 128x128.

**Result:** Round banks -46316.98, -46320.03, -46308.54, -46320.60, -46314.83 uHa/e (chain SE 6-7.3, slow modes). Fresh direct avg(r2..r5) **-46311.19 +- 3.29 uHa/e** (chain SE, R-hat E 1.023 / log|psi| 1.060, halves -46307.57/-46314.82, acc 0.453); avg(r3..r5) reweighted on same bank -46312.67 +- 3.21 (ESS 0.999), seed reweighted -46303.84 +- 3.59 (paired gain ~7.4). Upstream PR #47 claims -46311.895 +- 3.932 uHa/e, so candidate is equal within 0.2 combined SE and does not clear the pre-registered >3 combined SE gate. **Inconclusive (Muse)**: measured, below gate, not failed. PR #47 untouched, no submission. One extra SR step from avg35 on the confirm bank gained only 0.40 reweighted at radius 0.05 (negative at larger radii): family saturated near -46312.

**Checks:** periodicity/translation/swap max dlog|psi| <= 1e-13, signs correct; cusp FD -> 1/3; squeeze log|psi| means -491/-198/-88 at c=0.5/0.7/0.85 vs ordinary -52.4; Ewald/Madelung audit vs independent alpha=3/L,5/L,8/L sums agrees to <4e-6 uHa/e mean. No full verifier run (no candidate submitted).

**Worth retrying:** Only with angular/cross-width/four-body terms as in #47 itself, or iterated backflow; extension shells/widths bought ~7 uHa/e over the 35-parameter family, closing the gap to #47 but not passing it.

**Does it replace anything?** No.

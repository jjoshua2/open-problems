---
item: X-refit-42b30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_42_P_21_21_30, upstream PR #43
outcome: helped
evidence: Q-04 two full official verifier v1.14.3 runs (existing scorecards data/Q-04-42b30/)
branch: submit-heg2d-42-P-21-21-30-three-body-20261217 (PR #43, in place)
commit: de28cbfd
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/43
---

**What I tried:** Metadata-first check: PR #43 still quoted own-sampling
-31923.5 +- 5.0 uHa/e (2048 samples, local verifier not run), while Q-04 held
two full official-verifier v1.14.3 runs for the unchanged state. Claimed first
on research-index (063685e) after grepping all claim contents (Q-04-42b30
done, no active overlap); ran `library/lib.py find backflow cusp`. Pre-screen:
checkpoint sha256 419327f9... verified against metadata; smooth (1-r2/Lc2)^3,
(dist-Lc)^3 and (1-t)^3 cutoffs, cos/sin periodic shells, arcsinh in log form
- no MIC kink, no erf/asinh. VERIFIER_AUDIT.md/audit/status.csv: #43 not
flagged. Updated metadata/README/log/body to the verifier energy in place;
state/checkpoint unchanged. Lower pair-motion PR #309 open for same cell; #43
left open, not closed.

**Result:** Verifier energy only (tiered rule): Q-04 two full 65536-sample
runs, seeds 2317282248 (-31921.24 +- 1.07) and 1384048712 (-31923.24 +- 0.98),
both warn/qualified, combined **-31922.34 +- 0.72 uHa/e**, largest R-hat
1.0200, seeds differ 1.4 sigma, crowded starts clear, claim_ready true -
**81.4 uHa/e below listed patunz -31840.94**. Rhat warn both seeds; tails warn
(Hill 2.92) seed 2317282248; modes warn seed 1384048712; physics gates pass
including kinetic_paths/compression. C++ fast inner-loop kernel disclosed
(digit-identical where both exist; verifier RNG/Coulomb/statistics/gates
unchanged). Second sampler not run (disclosed; margin >>3 sigma). Earlier
own-sampling estimate superseded, consistent within 0.2 sigma. PR #43 head
de28cbfd, CI validate SUCCESS, mergeable.

**Checks that failed or were skipped:** No new verifier run in this lane
(Q-04 scorecards reused, checkpoint SHA matched). Second sampler not run.

**Worth retrying under other conditions?** Only if the state changes.

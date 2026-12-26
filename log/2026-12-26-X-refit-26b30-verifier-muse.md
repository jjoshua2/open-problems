---
item: X-refit-26b30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: check
core_hours: 0.2
gain: 112.3 uHa/e below listed (0.35%)
date: 2026-12-26
system: HEG2D/square_26_P_13_13_30
outcome: helped
evidence: own verifier run
branch: submit-heg2d-26-P-13-13-30-spin-three-body-20261217
commit: 41932fc37b577124b8c542167ddba4453cb6b206
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/42
---

**What I tried:** Metadata-first check. PR #42 still quoted a 32768-sample verifier v1.11 estimate -31962.07 +- 1.39 uHa/e, while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Checked VERIFIER_AUDIT.md / audit/status.csv first: #42 not flagged. Checkpoint sha256 29726527... verified against metadata. Smoothness pre-screen by inspection: periodic smooth ODE flow, base terms C2 at cutoff, no MIC kink. Claimed first on research-index (48c363d) after grepping claim contents; library/lib.py not run (cloned-content execution-risk), INDEX text search replicated, pushes via GitHub API.

**Result:** PR #42 updated in place to Q-04 verifier energy only: two full 65536-sample runs, seeds 3619237592/2191765707, combined **-31962.16 +- 0.73 uHa/e**, both warn/qualified, largest R-hat 1.0199, seeds differ 1.1 sigma, crowded starts clear, claim_ready true, **112.3 uHa/e below listed patunz -31849.88**. CI validate SUCCESS, mergeable, head 41932fc. State/checkpoint unchanged.

**Checks that failed or were skipped:** rhat/tails warn (Hill 2.65/2.51); modes/ess/sigma_agreement/thermalisation/acceptance pass. Second sampler not run (disclosed in entry; margin >>3 sigma, tails warn). No new verifier run in this lane; no own-sampler energy quoted as entry energy.

**Why it worked or failed, if known:** Q-04 full runs already existed; only the entry text/metadata lagged.

**Worth retrying under other conditions?** Second sampler only if maintainer asks; lower pair-motion PR #305 / own-energy #236 open for same cell, #42 left open not closed.

**Does it replace anything?** Supersedes the 32768-sample v1.11 estimate as PR #42 entry energy.

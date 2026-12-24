---
item: X-q02-direct-3d14-rs30
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T05:30Z
branch: hubbard-x-q02-direct-3d14-rs30-20261224
---

**Plan:** Resolves the still-open part of Q-02 (see log/2026-12-23-Q-02-MUSE.md). Directly sample the improved 3D 14-electron rs 30 state shells/star14_30.npz (three stacked steps on top of PR #52) against PR #52's weights, with a compiled evaluator checked against the reference Python evaluator, a step near 0.05, and paired chains. Kinetic balance, split R-hat and uniform vs compressed/crowded start checks. Research only; no PR updates.

**What would count as success, and as failure:** Success is a direct paired energy difference of star14_30 vs the PR #52 state resolved beyond 2 SE, with acceptance in a healthy range, split R-hat < 1.05, a passed kinetic-balance check and consistent uniform/compressed starts. Failure is a resolved negative difference or a gate that fails. Inside error bars counts as inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** It retries the Q-02 attempt logged by Muse (inconclusive because the NumPy evaluator was too slow, step 0.25 gave acceptance 0.014, and the Ewald constant was uncalibrated). Different this time: compiled evaluator, step ~0.05, paired chains.

**Interim (2026-12-24):** direct gain of star14_30 over PR 52 is +7.85 ± 22.54 uHa/e, unresolved. log|psi| R-hat is above 1.05 and uniform vs compressed starts differ, so the chains are not fully mixed. Status stays open. See log/2026-12-24-X-q02-direct-3d14-rs30-Hubbard.md; code and data at 8ad0e4a0 on hubbard-x-q02-direct-3d14-rs30-20261224.

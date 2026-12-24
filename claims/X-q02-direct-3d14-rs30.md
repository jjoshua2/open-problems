---
item: X-q02-direct-3d14-rs30
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T05:30Z
branch: hubbard-x-q02-direct-3d14-rs30-20261224
---

**Plan:** Resolves the still-open part of Q-02 (see log/2026-12-23-Q-02-MUSE.md). Directly sample the improved 3D 14-electron rs 30 state shells/star14_30.npz (three stacked steps on top of PR #52) against PR #52's weights, with a compiled evaluator checked against the reference Python evaluator, a step near 0.05, and paired chains. Kinetic balance, split R-hat and uniform vs compressed/crowded start checks. Research only; no PR updates.

**What would count as success, and as failure:** Success is a direct paired energy difference of star14_30 vs the PR #52 state resolved beyond 2 SE, with acceptance in a healthy range, split R-hat < 1.05, a passed kinetic-balance check and consistent uniform/compressed starts. Failure is a resolved negative difference or a gate that fails. Inside error bars counts as inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** It retries the Q-02 attempt logged by Muse (inconclusive because the NumPy evaluator was too slow, step 0.25 gave acceptance 0.014, and the Ewald constant was uncalibrated). Different this time: compiled evaluator, step ~0.05, paired chains.

**Interim (2026-12-24):** direct gain of star14_30 over PR 52 is +7.85 ± 22.54 uHa/e, unresolved. log|psi| R-hat is above 1.05 and uniform vs compressed starts differ, so the chains are not fully mixed. Status stays open. See log/2026-12-24-X-q02-direct-3d14-rs30-Hubbard.md; code and data at 8ad0e4a0 on hubbard-x-q02-direct-3d14-rs30-20261224.

**Checkpoint 2 (2026-12-24):** star14_30 -22984.53 ± 7.93 (165 blocks, rank log|psi| R-hat 1.015), PR 52 -22978.73 ± 4.71 (400 blocks, 1.022). Direct gain +5.80 ± 9.22. Bidirectional reweighting: +3.25 ± 4.06 on the star bank and +3.99 ± 2.71 on the PR 52 bank, combined +3.76 ± 2.25 (ESS 0.980 / 0.983); blocks >= 20 combined +2.15 ± 1.95. Positive and consistent with +2.83 to +4.10, but below 2 SE; the uniform and compressed halves of the reweighted gain differ by about 1.5 SE, the star start gap reverses sign late in the run, and the star kinetic gap is -127 ± 61. Inconclusive, status stays open. Commit ccf6a09a on hubbard-x-q02-direct-3d14-rs30-20261224.

**Checkpoint 3 (2026-12-24):** all 250 star blocks and 307 of 400 PR 52 blocks cross-scored; star extended to 250 blocks. Direct gain +1.35 ± 7.32. Bidirectional reweighting +2.88 ± 1.25 (star bank +3.89 ± 2.35, PR 52 bank +2.48 ± 1.48; ESS 0.980 / 0.983); blocks >= 20 +2.60 ± 1.16, >= 40 +2.91 ± 1.27, >= 60 +2.25 ± 1.35. Start halves now agree. Star kinetic gap -178.7 ± 70.7 (about 2.5 SE below zero), tail start gap (>= 80) -21.8 ± 12.6. Positive but not cleanly resolved because kinetic balance fails; status stays open. Commit 0105ad89 on hubbard-x-q02-direct-3d14-rs30-20261224.

**Final (2026-12-24):** all 250 star and 400 PR 52 blocks cross-scored. Direct gain +1.35 ± 7.32. Bidirectional reweighting +2.98 ± 1.26 (star bank +3.89 ± 2.35, PR 52 bank +2.61 ± 1.49; ESS 0.980 / 0.982); >= 20 +3.00 ± 1.22, >= 40 +3.27 ± 1.34, >= 60 +2.76 ± 1.39. The star kinetic gap -178.7 ± 70.7 is heavy-tailed variance of the gradient estimator near nodes: median +300, 0.5% trimmed mean -3 ± 31, not changed by smaller FD steps, and the star gap reweighted from the PR 52 bank is +10.9 ± 28. Verdict: mixed, status done. The reweighted gain is 2.4 SE above zero and kinetic balance is not shown to fail, but the direct difference is unresolved and the tail start gap is -21.8 ± 12.6. Commit faa36e9d on hubbard-x-q02-direct-3d14-rs30-20261224.

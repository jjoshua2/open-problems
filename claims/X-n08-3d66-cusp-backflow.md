---
item: X-n08-3d66-cusp-backflow
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T07:22Z
branch: hubbard-x-n08-3d66-cusp-backflow-20261224
---

**Plan:** N-08 follow-up. At sc_66 rs 1 (entry, branch qmbl-heg3d-sc66-sjb) and rs 5 (entry b0a32c04, research/heg3d-sc66/submission-sc66b5), measure the like-spin backflow contact slope, build (a) the minimal projection onto eta_par'(0)=0 and (b) a constrained refit keeping the constraint exact, and compare each in pairs against the unconstrained baseline with reweighting, fresh direct samples from uniform and compressed starts, kinetic balance, R-hat and crowding checks.

**What would count as success, and as failure:** Success: exact zero like-spin backflow slope by construction (finite-difference check) and a paired energy difference that is not worse than baseline beyond error. Failure: the constraint worsens the paired energy by more than 2 SE, or creates crowding / kinetic mismatch. Inside error bars = inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** Follow-up of N-08 (done, inconclusive at sc_66); Q-14 saw no cost at 114e rs 5, 10.

**Status note (2026-12-24, Hubbard):** kept open. Slope constraint verified exactly at rs 1 and rs 5 (projected like-spin slope 0.250000). rs 1 projection minus baseline -87 +/- 678 uHa/e (inconclusive). rs 5 energies not evaluated and constrained refit not run (unresolved): VMC runs stopped by box OOM kills. Log: log/2026-12-24-X-n08-3d66-cusp-backflow-Hubbard.md. Code: branch hubbard-x-n08-3d66-cusp-backflow-20261224, commit 3317ffda5013599ffadf28d189fbbc2ec5efb8d0.

**Status note (2026-12-24 03:58 ET, Hubbard):** kept open, unresolved. rs 5 VMC extended to 17-24 blocks (cross-start log|psi| R-hat 1.041 base, 1.048 proj). On the baseline-sampled rs 5 runs only: paired local proj - base -767 +/- 199 and -709 +/- 156 uHa/e, but reweighted +827 +/- 168 and +906 +/- 170 uHa/e (ESS frac ~0.53); heavy-tailed local differences. Projection-sampled runs not yet evaluated; rs 1 not extended; constrained refit not run. Commit 6448a782.

**Status note (2026-12-24 04:45 ET, Hubbard):** done, outcome mixed. rs 5 raw projection minus baseline +754.3 +/- 217.6 uHa/e direct, +971.7 +/- 178.9 bidirectional. Constrained refit after 8 SR steps (not converged): paired refit - base +706.0 +/- 108.1 and +752.4 +/- 96.0 on the projection-sampled runs. rs 1 -87 +/- 678 (inconclusive). Commit cd3a9f02 on hubbard-x-n08-3d66-cusp-backflow-20261224. Log: log/2026-12-24-X-n08-3d66-cusp-backflow-Hubbard.md.

---
item: X-Holstein-AP8-Temple-residual-refinement
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T10:24Z
branch: research-index
index_commit: 61e712a89c9e6b515f62f126e8cec0314a318444
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed frozen M10 centered trial full residual one-step Krylov refinement with exact H moments and inherited same-D8 invariant-sector certified pole, minimize certified interval rather than energy alone
prior: X-Holstein-AP8-ground-variance-pole independently exact full solution width .01t; X-Holstein-AP8-exterior-resolvent-residual scoped nonwin
baseline: full certificate at 61e712a89c9e6b515f62f126e8cec0314a318444, q SHA256 f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423, beta -11.177345839943, physical L -11.398161391492 U -11.388161391493
change: one fixed Krylov residual direction Hpsi, derive exact full-domain moments through H^4 (complete exterior rank12), choose one deterministic rational coefficient by prospective Temple interval minimization rule, evaluate exact refined mean/variance without cutoffs. Keep beta and exact class bracket fixed.
gate: at least 50 percent reduction of width .01t, target .005t intermediate, stretch .001t; user ultimate width .00001t requires staged methods. Independently recheck exact moments and coefficient, no physical bound from numeric proposal, no worse than baseline. No parameter/rank scan after frozen selection.
budget: 2 CPU cores initial 20min, <=3GiB RSS, one residual direction (rank2), no refit or extra rank. Stop on arithmetic/compute blocker or failed gate; retain baseline accepted problem solution. No public solution submission without user review.
---

**Overlap check.** Prior two AP8 claims independently closed in 61e712a8. Postarchive actual audit fd0fca7ec158d050dcfbc68de1f5b90759c02dcfb091bd0b62acf60114d76f9f flags only a wording issue in own tail log; repaired in this commit. User explicitly asked five digits accuracy; this distinct one-step variance minimization preserves inherited pole, no active other AP8 method. No blind scope.

**Progress 2026-12-30 10:29 UTC.** Independent exact audit completed. One frozen two-vector residual direction and deterministic grid; k=-704, mean−11.38827670796670559, variance .00056343909328507225; current L−11.390231215833 after separately verified stronger beta, U−11.388276707966. Independent exact all-rank scatter and combination receipt. No external solution acceptance. [Final log](../log/2026-12-30-X-Holstein-AP8-Temple-residual-refinement-Dot.md).

---
item: X-pyrochlore-size-refit
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-30T18:51Z
branch: research/pyrochlore-size-refit
index_commit: 0d713b536cd46ed1ff1c7a69b3edc65e7cd54cda
system: Heisenberg/pyrochlore-2x2x6_96_P and Heisenberg/pyrochlore-3x3x3_108_P
method: Global quadratic refit then retained versus reset bond directions on a positive bridge
prior: X-spin-node-transfer, X-retained-direction-large, X-trained-cubic-magnets
baseline: 60ea2a5484b5bca83538671f8f8b84acee0207a2 bounded second-order checkpoints #245 c64aa34c and #325 3274734c
change: Free the two linked polynomial weights, then test the incremental effect of keeping the previous direction in a bond response fit with projected variance diagnostics.
gate: Require greater than 3 paired chain SE lower energy per site, same sign on two fresh seeds and stable chain omissions. Compare against the queued value separately at 3 combined SE. Inspect tails, mixing and parent recovery before promotion. Only count a new record after a clean frozen verifier pair.
budget: CPU up to 3 core hours for staged screens on two cells. Stop on failed numerical controls or unstable effects. Consider a pair only after a credible screen and throughput check.
---

**Overlap check.** The prior signed transfer failed both pooled tail checks on 96. X-trained-cubic-magnets covered pyrochlore 64 and shuriken 96. Neither active 1024 nor 384 job overlaps. No changes to queued states. Checked the index and upstream entry heads through GitHub. Research pin 248067cf.

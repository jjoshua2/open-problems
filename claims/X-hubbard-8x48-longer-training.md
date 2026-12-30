---
item: X-hubbard-8x48-longer-training
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: open
claimed: 2026-12-30T22:01Z
branch: claude-joint-size-fit-20261224
index_commit: a6a33dee138e7e4f5d9157245e0f6bcfa6c56876
system: Hubbard/rectangular-8x48_384_P_176_8
method: propagator backflow with two-body response, stochastic reconfiguration on the cell itself
prior: X-hubbard-response-8x48-carried (34 steps after the carry, still falling by about 0.0002 per ten steps before the rate was lowered)
baseline: X-hubbard-response-8x48-carried, -0.681323(15) from a full pair, checkpoint b5e6deff
change: ten more training steps at a higher rate, nothing else
gate: new minus old energy on the same samples, below -0.00005 per site and by more than 3 standard errors; otherwise stop
budget: about 6 core-hours for the steps and 3 for the comparison, stop or pause by 2026-12-30T23:50Z; a full pair (50 core-hours) only if the gate passes
---

**Overlap check.** #220 and the entry prepared from X-hubbard-response-8x48-carried stay as they are. The sum over three stripe positions belongs to X-hubbard-three-positions-6x64 on 6x64; no open claim names it on 8x48, and this one doesn't cover it.

**Progress.** Saves after every step (about 8 minutes), so it can be continued after a pause.

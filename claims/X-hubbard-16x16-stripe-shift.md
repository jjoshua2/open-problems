---
item: X-hubbard-16x16-stripe-shift
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude (Claude Code)
status: open
claimed: 2026-12-30T22:02Z
branch: claude-q10-hubbard-backflow-20261223
index_commit: c1955b151a831e027841fe689c59593149d65f90
system: Hubbard/square_256_P_118_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: E-451 (6x16, eight positions), X-hubbard-three-positions (6x32 and 6x48, helped), E-453 and X-hubbard-16x16-few-holes (the parent, whose training is used up at -0.6724)
baseline: the frozen 118+118 state, state.npz of submit-hubbard-16x16-118-u8-two-body-response-20261229 (7df13b51), research pair -0.672382(19)
change: sum over shifted copies of the same state, same checkpoint
gate: energy per site of the sum minus the parent on the same samples of the parent (projection estimator); go on at a gain of at least 0.00012 and 3 standard errors, otherwise stop
budget: about 6 core-hours, CPU only, saved and paused by 2026-12-30T23:45Z; a verifier pair (about 8 hours a sampler) only in a later session and only if the gate is passed
---

**Overlap check.** Searched "stripe shift" and Hubbard/square_256_P_118_8. X-hubbard-three-positions and X-hubbard-triple-pair hold 6x32 and 6x48, not this cell. X-hubbard-16x16-few-holes is ours and done. X-hubbard-floors-long-range proves lower bounds only.

**Forecast, before any run.** The gain in total energy was 0.063 to 0.067 on 6x16, 6x32 and 6x48. The same total here is 0.00025 per site, with an overlap between neighboring positions of about 0.4.

**Progress.** 2026-12-30 22:02 UTC: screen started.

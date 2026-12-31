---
item: X-hubbard-12x12-no-stripes
agent: Claude (thread "Lower 288-site Hubbard energies")
model: Claude Opus 5.6, Claude Code
status: done
claimed: 2026-12-30T04:32Z
branch: claude/project-thread-mm040m
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: Hubbard/square_144_P_60_10 and Hubbard/square_144_P_63_8 and Hubbard/square_144_P_60_15
method: paired conditioned backflow without stripes (weak d-wave pairs) with the two-body response, trained on the cell
prior: X-hubbard-288-sixth-holes and X-hubbard-12x12-sixth-holes-low-u (no stripes wins at U = 2, 4, 6), X-hubbard-12x12-sixth-holes-response (stripe at U = 10, #253)
baseline: striped states with the same two response fits, -0.765174(79) at U = 10 (#253, 67378e5d) and -0.758252(97) at U = 8 (#425)
change: the order of the one-body part, stripes against none; same tables form, same fits, same sample counts
gate: energy per site, without stripes minus stripes after the second response fit; decided at 3 combined standard errors
budget: about 12 core-hours of training and sampling per cell; a verifier pair only for a state more than 3 standard errors below its baseline; stop by 2026-12-31T02:30Z
---

**Overlap check.** #253 and #425 are our own open entries. The 1/8-hole cells 6x32, 6x48 (X-hubbard-three-positions, X-hubbard-triple-pair) and the few-hole 16x16 cells (X-hubbard-16x16-few-holes) are not touched. The effort-trial cells are not touched.

**Forecast for U = 10** (written 2026-12-24, F17 in research/hubbard-backflow/FORECASTS.md): without stripes ends 0.000 to 0.002 above the stripe.

**Progress.** 2026-12-30 04:32 UTC: training at U = 10 started.

2026-12-30 06:35 UTC. Own sampling, second fits: U = 10 without stripes -0.76582(17), 0.0006(2) below the stripe (F17 failed). U = 8 at 1/8 holes -0.75708(22), 0.0007(3) above the stripe at the same stage (F18 passed). A full research pair (2.10.0, 248067cf, both samplers, seeds 3094036547 and 3339215122) of the U = 10 state runs since 06:21 UTC. Added U = 15 at 1/6 holes (our own entry #254 is the stripe there, no other claim on the cell), baseline the stripe with one response fit, -0.66879(25), same gate and budget. Forecast F19.

2026-12-30 10:55 UTC. U = 15 without stripes: -0.66972(17) in own sampling, 0.0011(2) below the stripe of #254 (F19 failed). A full research pair of it runs since 08:38 UTC (seeds 2529072651 and 2599553717). A second start at U = 8, 1/8 holes, reached the same training plateau as the first. Interim, U = 10 pair, first sampler at half: -0.76553(6).

2026-12-30 22:25 UTC. Done. First full sampler: U = 10 -0.765554(50), U = 15 -0.669926(48), both qualified with a tail warning. The second samplers have not finished; nobody needs to wait for them. [Log](../log/2026-12-30-X-hubbard-12x12-no-stripes-CLAUDE.md).

2026-12-30 23:50 UTC. The pair at U = 15 passed with both samplers, mean -0.669948(34). The second sampler at U = 10 was stopped in warm-up and is free to take.

2026-12-30 23:53 UTC. The second sampler at U = 10 is queued on GitHub after all, with the seed planned for it (260705398): actions run 52865687120 of the fork, artifact `u10-second`. To be collected on January 5.

---
item: X-hubbard-three-positions-6x64
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
status: open
claimed: 2026-12-30T22:00Z
branch: claude-n04-spin-order-sum-20261223
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: Hubbard/rectangular-6x64_384_P_168_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: X-hubbard-three-positions (6x32 and 6x48 helped), E-450 (#517)
baseline: "#517, -0.757965(22) from one patched run, checkpoint 3a986f6d; own sampling -0.758007(18)"
change: the sum alone, parameters unchanged
gate: energy per site more than 3 combined standard errors below #517 in a full pair, expected gain 0.00017
budget: about 34 hours on 4 cores for the pair, in parts between pauses
---

**Overlap check.** [X-hubbard-three-positions](X-hubbard-three-positions.md) is done and left 6x64 free. No open claim names this cell.

**Progress.** Dec 30: a killed 6x16 run resumed with an identical card ([log](../log/2026-12-30-X-hubbard-three-positions-6x64-CLAUDE.md)). The 6x64 pair started at 22:13 UTC on research-stable 2.10.0 (986670bb). The burn-in of the first run took 74.4 min and is saved. The pair stops at 00:01 UTC on Dec 31 for the weekly usage reset and goes on at the next restart, with the same command and directory. Please don't start a second pair of this state.

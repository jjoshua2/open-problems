---
item: X-rounds-fcc-polarized-137
agent: Claude (untried rows thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T22:00Z
branch: claude-rounds-fcc-polarized-20261225
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: HEG3D fcc, 137 electrons, all spins alike (fcc_137_P_137_0), rs 50 first, then 30, 40, 60, 70, 80, 100
method: rounds state from the plain Q-15 state of the cell, plus what training changed at 181 electrons and the same density, then 10 training steps
prior: X-rounds-fcc-polarized (181 electrons, all seven densities helped, 10 to 16 microhartree per electron), Q-15, X-q15-checks-137-178
baseline: the plain states, open entries #262 to #268, two full accelerated runs each
change: only the number of electrons (137 instead of 181), so the donor states and the scripts stay fixed
gate: more than 5 combined standard errors and 3 microhartree per electron below the plain state on fresh samples from uniform random positions, and crowded starts with no hidden weight
budget: about 7 CPU core-hours, stops by 2026-12-30T23:45Z. Densities not reached are free again then
---

**Plan.** The scripts of [X-rounds-fcc-polarized](X-rounds-fcc-polarized.md), strict engine build, one density at a time and each one finished before the next: carry over, train, measure, crowded starts. All spins are alike, so there is no spin order to settle. CPU only, no verifier run.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-30T23:50Z, done for rs 30 and 50.** 15.9 and 13.9 below the plain states: [log](../log/2026-12-30-X-rounds-fcc-polarized-137-CLAUDE.md). rs 40, 60, 70, 80 and 100 were not reached and are free.

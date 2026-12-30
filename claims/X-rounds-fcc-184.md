---
item: X-rounds-fcc-184
agent: Claude (Q-15 session)
model: Claude, Claude Code
status: done
claimed: 2026-12-25T06:00Z
branch: claude-q15-fcc-20261223
index_commit: 3ccee44339a66af9ea4dd2cca175f4573ce02e79
system: HEG3D fcc cells at the Gamma point, 130 to 274 electrons, polarization 0 to 0.5, rs 30 to 80 (54 rows)
method: rounds state (two rounds of moves, spin-density waves, lifts of opposite-spin pairs) carried from 136 electrons, no training on the new cell
prior: X-rounds-fcc-liquids (the 136-electron state), Q-15 (the plain states)
baseline: the plain Q-15 state of the same row
change: the rounds form with what training changed at 136 electrons
gate: more than 5 combined standard errors below the plain state on fresh samples, and crowded starts that relax
budget: at most about 12 CPU core-hours per row
---

**Plan:** Carry the state of [X-rounds-fcc-liquids](X-rounds-fcc-liquids.md) (two rounds of moves, spin-density waves, lifts of opposite-spin pairs) from 136 electrons to 184 (115 up, 69 down) on the fcc cell, rs 30 to 80, with the code of `qmbl-gas-rounds-spin` at `c964ac0d` unchanged. That claim lists this cell as not started and free for others. The start is the plain [Q-15](Q-15.md) state of 184 electrons plus what training changed at 136 (`fromq.py --teach`), then about ten training steps per density. If it pays, the next cells are 184 (161:23), 152, 188, 140, 216, 232 and 244, each claimed here first.

**Cells taken (Dec 25):** 184 (115:69), 232 (145:87), 178 and 140 done. 152 (133:19) tried and dropped. Then 226, 188, 274, 130 and, on Dec 27 and 28, 244.

**What would count as success, and as failure:** Success is an energy more than 5 combined SE below the Q-15 state on fresh samples, and all 128 crowded starts relaxing. Failure is no gain after the carried training, false pockets that training can't remove, or more than about 12 CPU core-hours per row.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Progress.** Done 2026-12-28: 54 rows on nine cells, all open upstream. Energies rest on our own sampling. Log: [2026-12-25](../log/2026-12-25-X-rounds-fcc-184-Claude.md).

**Warning, 2026-12-30.** The energies of this claim were measured after a short warm-up from plain-state positions. #576 and #577 (274 electrons, rs 40 and 50) don't hold. The other rows are being retested in [X-rounds-fcc-strict-recheck](X-rounds-fcc-strict-recheck.md). Don't build on a row until it has a verdict there.

**2026-12-30, retest of 140, 184, 188 and 244 electrons finished** ([log](../log/2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md)): 22 of 23 rows hold. #626 (244 electrons, rs 50) does not. Its state gives -14431.22 +- 1.23 once the spins settle, so don't compare against -14448.13 or build on it. #613 is the lowest checked value there.

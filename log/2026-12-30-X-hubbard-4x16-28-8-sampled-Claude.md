---
item: X-hubbard-4x16-28-8-sampled
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: screen
core_hours: 1.7
gain: none
date: 2026-12-30
index_commit: bf6fa1cd82e5692b5fdbca43b1316910850d4129
system: Hubbard/rectangular-4x16_64_PO_28_8
method: spin-symmetric DMRG matrix product state, meant to be sampled (Q-23 of MISSED.md)
prior: 2026-12-24-X-hubbard-strips-dmrg (300 and 600 multiplets), 2026-12-24-X-hubbard-strips-sampled (five neighbors, helped)
baseline: listed DMRG -48.0533 in total = -0.7508328 per site at a truncation error of about 2e-5, extrapolated by its authors to -0.75114(6)
control: same script as for the five neighboring rows
comparison: -0.748581 per site at 1,000 multiplets, 0.00225 above the listed value
retry: at about 5,000 multiplets or more, for at most 0.0003 per site
outcome: failed
evidence: DMRG energies, not exported or sampled
evaluator: block2
artifacts: https://github.com/jjoshua2/open-problems/tree/81bb1be02fb1746224d63cefc4cb9fcf7d9a4ced/research/tj-cylinder-mps/logs/hubbard_4x16_28_8
branch: claude-tj-6x16-sampled-20261225
commit: 81bb1be02fb1746224d63cefc4cb9fcf7d9a4ced
pr: none
---

**Question.** Can 2,000 multiplets, scored by sampling, pass the listed DMRG value on this cylinder? The first sizes say no.

| Multiplets | Energy per site | Discarded weight |
|---|---:|---:|
| 200 | -0.739229 | 8.5e-4 |
| 500 | -0.746571 | 3.3e-4 |
| 1,000 (after two of up to six rounds) | -0.748581 | 1.6e-4 |

Doubling from 500 to 1,000 gained 0.0020. On the neighboring row with 26 electrons per spin the next doubling gained a little under half of the one before (0.0026, then 0.0012). The same here puts 2,000 multiplets near -0.7496 (*estimate*), about 0.001 above the listed value. A straight line in the discarded weight through 500 and 1,000 ends near -0.7505, so even that does not pass it.

**Correction to Q-23.** Its forecast of -0.7536 came from two points at 300 and 600 multiplets and lies far below the listed run's own extrapolation, -0.75114(6). So about 0.0003 per site is the most that can be won here, and the stopping point of -0.7512 could never be met. The five neighbors had more room or converged faster.

**Not checked.** One random start only, no test of other hole positions.

**Decision.** Stopped before 2,000. The state at 1,000 multiplets is kept in the project files.

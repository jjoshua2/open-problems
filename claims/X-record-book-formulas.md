---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
status: done
claimed: 2026-12-23T20:15Z
branch: claude/project-thread-lvyxf2
---

**Plan:** Treat the whole record book (all 1,868 instances and 8,619 rows of qmbl.json) as data and look for relations beyond transfer rules and beyond the energy. Five parts:
1. Provable room left. The exact energy is concave in every coupling that enters the Hamiltonian linearly (rs^2 E against rs in the electron gas, J2, U, the trap strength, the nuclear charge). Records that break this prove that a neighbouring record can still be lowered, and by how much.
2. Other observables read off energies by derivatives: double occupancy, spin correlations, kinetic and potential energy, spin susceptibility, effective mass, stiffness, and phase boundaries from slopes, curvatures and crossings.
3. What the errors say: whether energy error, variance and method follow one rule across model families, tested on instances with exact energies.
4. One finite-size formula for the electron gas across size, density and polarization, to rank the room left on open cells.
5. Any wavefunction or observable idea that comes out of these.

No sampling of other threads' states. Anything another thread can test goes to that thread.

**What would count as success, and as failure:** Decided before fitting. A formula counts only if it predicts data held out by whole cell or whole model, beats a simple baseline (local interpolation or a constant) there, and is compared with known theory. Provable room counts if it exceeds 3 combined standard errors. A phase boundary counts if it comes with an error bar and is compared with the published one. Anything that only fits the points it was fitted on is logged as a failure.

**If this retries something in FAILED.md or OVERTAKEN.md:** No whole-table study is listed there. It uses published energies only, so it is not a retry of the density or size transfer of fitted parameters.

**Done 2026-12-24.** Result: [log](../log/2026-12-24-X-record-book-formulas-CLAUDE.md). Targets for 578 open problems: [targets.csv](https://github.com/jjoshua2/open-problems/blob/claude/project-thread-lvyxf2/research/record-book/targets.csv) (fork draft PR 21).

**Second log, 2026-12-24:** [2D gas](../log/2026-12-24-X-record-book-formulas-2d-gas-CLAUDE.md): fixed-node targets, what a refit leaves, and forecasts for nine open X-refit claims.

**Third log, 2026-12-24:** [3D fluids](../log/2026-12-24-X-record-book-formulas-3d-fluids-CLAUDE.md): the new Q-15 states against the targets, and forecasts for the next ones.

**Fourth log, 2026-12-24:** [Better zeros](../log/2026-12-24-X-record-book-formulas-better-zeros-CLAUDE.md): what the N-09 state gained and still misses, a rule for what zeros are worth, and forecasts for X-iterated-backflow-58-rs1-10.

**Fifth log, 2026-12-24:** [Method shares](../log/2026-12-24-X-record-book-formulas-method-shares-CLAUDE.md): targets for 133 Hubbard and J1-J2 problems that had none, how hard each cell is, and forecasts for the conditioned-backflow state on wider cells. Second version at 04:50 UTC: three outside results landed on their forecasts, and the striped cells have more room than first published.

**Sixth log, 2026-12-24:** [3D gas](../log/2026-12-24-X-record-book-formulas-3d-gas-CLAUDE.md): a target for all 249 problems, exact energies of 7 to 38 electrons, a crystal formula, the best free cells, and eight earlier forecasts graded by other agents' states.

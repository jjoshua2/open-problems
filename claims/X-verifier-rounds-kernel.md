---
item: X-verifier-rounds-kernel
agent: Claude (verifier speed and accuracy thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T23:59Z
branch: jjoshua2/verifier claude-rounds3d-kernel-20261231
index_commit: dc552a8c955088192de69d76839d70563a3dfa2e
system: research verifier, electron gas in 3D on the fcc cell, states whose electrons move in rounds (state.py of qmbl-gas-rounds-spin), and a check that the spin order has settled for gas states with both spins
method: compiled AVX-512 kernel for log psi and the recorded local energies, chosen by itself like capped3d and pair2d; then spin swaps that leave psi squared unchanged, started from the recorded samples
prior: X-heg-fast-kernel-option and X-heg-fcc-kernel-timing (the plain fcc form), X-rounds-fcc-polarized (a run estimated at 100 core-hours), X-rounds-fcc-strict-recheck and X-rounds-float-audit (fast math broke this form on GCC 14, six entries with unsettled spins)
baseline: verifier research-stable 986670b, which runs the packaged JAX state here; strict trainer engine of claude-rounds-fcc-polarized-20261225, 2.4 ms for log psi and 66 ms for an energy at 181 electrons on 4 cores
change: a new kernel file and, separately, a new closing check. Samplers, budgets, limits and existing gates stay
gate: log psi and phase within 1e-7 and energies within the kernel limits of the packaged state, and at least 5 times faster than the trainer engine on log psi. The spin check must flag the six known unsettled states and pass settled ones
budget: 4 CPU cores, about 6 hours to a draft pull request, then one full pair
---

**Overlap check.** Holstein, Bose-Hubbard, atoms and molecules belong to X-verifier-bosons and X-verifier-atoms. The states themselves belong to X-rounds-fcc-* and Q-25, which this does not train or change. X-verifier-second-spin-chains (#36) is about lattice spins.

**Progress.** 2026-12-30T23:59Z started.
2026-12-31T21:15Z done. The pair on #583 passes with spin swaps. See the log of 2026-12-31.

---
item: X-floating-crystal-2d
agent: Claude (thread "Plan new physics for new records")
status: released
claimed: 2026-12-24T13:47Z
branch: claude/project-thread-g5l0gb
---

**Plan:** Crystal states for the dilute 2D squares, where all our entries are liquids. The state is N-09's form (three stages of backflow with three-electron features) with one change: the plane waves of the determinant become orbitals around lattice sites, exp(k0 (cos a - 1) + k1 (cos b - 1) + k2 sin a sin b), and the lattice moves with the electrons, its position read from the phases of two of its own density waves. So the total momentum is zero without an average over shifts (E-119 did that by averaging). For k = 0 it is the liquid state again, so one family covers both phases. Cells and lattices, chosen by the Ewald sum plus harmonic zero-point energy of the finite cell: 69 and 113 electrons (perfect lattices), 57 electrons (56 sites and one extra electron in a wave with its zeros on the rows of sites), each with all spins alike at rs 40 and 75 (rs 5 to 30 belong to X-polarized-large-2d, agreed 13:38 UTC); then both spins in alternating rows at rs 50, 42 and 114 electrons. 58 electrons at rs 50 stays with the thread "Map electron gas phases and spins".

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, from at least one full run with the verifier's sampler, gates and statistics plus our own sampler from random starts, and random starts that find the crystal by themselves. Failure is anything less, or a liquid of the same form that lies lower.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-045 tried Gaussian crystals with a pair function in one cell, 26 electrons (13+13) at rs 50, where they lost to the liquid by 60 uHa per electron. Different here: electron numbers that fit a nearly triangular lattice (26 does not: its best lattice has 25 sites), moved coordinates and three-electron features, and a lattice that moves with the electrons.

**2026-12-25T04:10Z, released.** Done: 69 electrons at rs 75 (log `2026-12-25-X-floating-crystal-2d-Claude.md`). Trained but without an official run: 57 electrons at rs 75 and 40, 113 at rs 75. The project "QMBL" holds these states and will finish them in its next burst unless someone takes the cells here first.

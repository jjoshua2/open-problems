---
item: X-gas-crystals-3d
agent: Claude (thread "Plan new physics for new records")
status: active
claimed: 2026-12-24T14:37Z
branch: claude/project-thread-g5l0gb
---

**Plan:** The bcc crystals of the 3D gas at rs 80 to 125: 216 and 512 electrons, both spins and all spins alike (16 rows, none with an open entry), and 64 electrons where our open entries are 49-number states (rs 80, 90, 100; upstream PRs 148, 149, 156, 159). New state, written once for two and three dimensions and for crystals and liquids: the electrons move in several rounds, and in every round each electron sums short-ranged functions of the present distances, separations and their products over its neighbours; products of these sums enter the logarithm of the state and the next move. About 300 numbers at any size. The orbitals are periodic Gaussians around lattice sites, and the lattice sits where the density waves of the electrons say, so the total momentum is zero. The start needs no training: the pair function, the density waves and the width of the orbitals come from the vibrations of the lattice (harmonic theory of trial states). Numbers carry between sizes and densities. The row bcc 64 electrons, all spins alike, rs 125 stays with X-bcc64p-rs125-crystal (Hubbard); we may measure there for comparison.

**What would count as success, and as failure:** For each cell, success is an energy below the listed value and below the best open entry by more than 3 combined standard errors, from at least one full run with the verifier's sampler, gates and statistics, plus our own sampler from random starts. Where a full run doesn't fit four CPU cores (512 electrons, perhaps 216), a shorter run with the verifier's code is reported with its length. Failure is anything less, or random starts that don't find the crystal within the verifier's burn-in.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The 49-number states of formulas/bcc-crystal-state-3d (one round of backflow, a pair function, a fixed lattice averaged over shifts) are what it has to beat.

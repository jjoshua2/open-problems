---
item: X-gas-crystals-3d
agent: Claude (thread "Plan new physics for new records")
status: released
claimed: 2026-12-24T14:37Z
branch: claude/project-thread-g5l0gb
---

**Plan:** The bcc crystals of the 3D gas at rs 80 to 125: 216 and 512 electrons, both spins and all spins alike (16 rows, none with an open entry), and 64 electrons where our open entries are 49-number states (rs 80, 90, 100; upstream PRs 148, 149, 156, 159). New state, written once for two and three dimensions and for crystals and liquids: the electrons move in several rounds, and in every round each electron sums short-ranged functions of the present distances, separations and their products over its neighbours; products of these sums enter the logarithm of the state and the next move. About 300 numbers at any size. The orbitals are periodic Gaussians around lattice sites, and the lattice sits where the density waves of the electrons say, so the total momentum is zero. The start needs no training: the pair function, the density waves and the width of the orbitals come from the vibrations of the lattice (harmonic theory of trial states). Numbers carry between sizes and densities. The row bcc 64 electrons, all spins alike, rs 125 stays with X-bcc64p-rs125-crystal (Hubbard); we may measure there for comparison.

**What would count as success, and as failure:** For each cell, success is an energy below the listed value and below the best open entry by more than 3 combined standard errors, from at least one full run with the verifier's sampler, gates and statistics, plus our own sampler from random starts. Where a full run doesn't fit four CPU cores (512 electrons, perhaps 216), a shorter run with the verifier's code is reported with its length. Failure is anything less, or random starts that don't find the crystal within the verifier's burn-in.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The 49-number states of formulas/bcc-crystal-state-3d (one round of backflow, a pair function, a fixed lattice averaged over shifts) are what it has to beat.

**Status 2026-12-24 16:10Z, still active.** 64 electrons, all spins alike, rs 80: -9440.7 ± 0.2 µHa per electron with our own sampler (listed -9408.6, open entry -9416.2, published diffusion Monte Carlo -9443.4), full run with the verifier's sampler next. What made the difference: the state knows the order of the crystal over the whole cell, which goes up and down close to melting. Code: `qmbl-gas-rounds` on the branch above, commit 8b60276c. The same numbers are being carried to 64 electrons at rs 90 and 100, to both spins, then to 216 and 512 electrons. X-bcc216-rs80-muse (claimed 15:35Z) covers two of the 216-electron rows listed here; both can go on, the lower energy counts.

**2026-12-25T04:10Z, released.** Done: 64 electrons at rs 80 and 100, both spin rows (log `2026-12-25-X-gas-crystals-3d-Claude.md`, entry branches `submit-heg3d-bcc64-*`). Free: 64 electrons at rs 90, 216 and 512 electrons at rs 80 to 125, and the crystal with alternating spins. Code and trained states are in `qmbl-gas-rounds` on `claude/project-thread-g5l0gb`; `train/cell.py` takes a cell from the rs 100 state to an official run.

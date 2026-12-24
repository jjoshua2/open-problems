---
item: X-lower-bounds-magnets
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6
status: done
claimed: 2026-12-24T05:15Z
branch: claude/project-thread-y4dqlj
---

**Plan:** Proved lower bounds on ground-state energies for periodic spin-1/2 magnets that have no floor in CERTIFIED_LOWER_BOUNDS.md: kagome, shuriken, Shastry-Sutherland (J = 0.7 and 0.8), J1-J2 square, and honeycomb if time allows. One cluster of 16 to 20 spins per lattice, with its bond weights and extra zero-average two-spin and four-spin terms optimized, then an exact integer positivity check. One proof covers every periodic cell that the cluster fits in.

**Left to others:** pyrochlore, t-J, the 8x8 Hubbard and electron-gas bounds (X-certified-lattice-and-gas) and the infinite triangular magnet (thread "Improve triangular magnet ground-state energy").

**What counts as success:** an exact certificate that replays from a pinned commit, plus an exact check of the averaging identity on every cell listed. Reported with the distance to our best upper energy. Nothing is submitted to QMBL until it accepts lower bounds (its issue 43).

**Extended (2026-12-24):** the same thread also proved both sides for seven two-electron quantum dots, eight STO-3G atoms and all 18 one-electron Holstein rings. Honeycomb was not done.

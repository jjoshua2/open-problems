---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 14
gain: 0.09% below the best waiting claim for g_d (0.6793 against 0.67991), 3.6% below the mark of the site (0.7050); a coupling, not an energy
date: 2026-12-25
system: spin-1/2 Shastry-Sutherland model on the infinite lattice, end g_d of the exact dimer phase (dimer coupling 1, square bonds g)
outcome: helped
evidence: proof by program (one core, 6.5 minutes, 1.5 GB), run in the sandbox script of Left to Solve; not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings/shastry-sutherland
commit: db34bd8
pr: 35 (draft)
---

**What I tried:** infinite strips of six and eight rows in one matrix-product state with full spin symmetry (up to 400 multiplets on a bond), in the layout of the empty-plaquette phase, joined at every seam by two layers of eight-spin rotation-invariant gates (680 parameters each). The strip is searched in the field of its seams: the derivative of the seam energy with respect to the densities of the edge rows, an operator on up to twelve spins, as a matrix-product operator.

**Result:** g_d <= 0.6793: at this coupling the program has a state with energy -0.375035 per site (error at most 4.8e-6), below the dimer energy of -0.375. Waiting claims on Left to Solve on 2026-12-25: best upper end 0.6799099 (#324850); mark of the site 0.7050; numerical estimates 0.675 to 0.69.

**Checks that failed or were skipped:** the first version with 400 multiplets needed 2.4 GB, over the limit of 2 GB; now 1.5 GB, with the same densities to the last bit. Nothing else failed. The contraction of both layers agrees with explicit vectors of 24 spins to 12 digits, for the fitted gates and for random ones. No reviewer of that site has read it yet.

**Added 04:15 UTC, attempts to break all four strip proofs (kagome, 8x8 Hubbard, square, this one):** for each a second program written from the text of the entry, in ordinary spin or occupation states, with its own list of bonds, order of gates and electron signs. It shares only the numbers of a small random strip, the couplings and the gates, and computes every term of the energy by itself. Agreement: 14 digits here and for Hubbard, 13 for the square lattice, 11 for kagome (its program shifts some densities by a period, which the resets change by 1e-11). The program of this entry also proves the same claim with OpenBLAS's Haswell and Zen kernels. Code: commit 9f00104, table in `research/strip-ceilings/README.md`.

**Why it worked or failed, if known:** the second layer, shifted by one column, recovers 85% of the energy lost at a seam on a 24-spin ring, against 76% with one layer. Weighting both sides of the field operator with the state cut it from about 280 to 17 channels, which made strips with 400 multiplets cheap enough to be found inside the program.

**Worth retrying under other conditions?** Yes. The same machinery (exact field, squeezed operator, balanced compression in the fits) fits any magnet without order: kagome with larger gates, the triangular lattice, J1-J2 at J2 = 0.5 to 0.6. More rows need more states: from 320 to 400 multiplets the limit fell by about 0.0002.

**For anyone who submits there:** the merge check of the site holds a run.py above 200,000 bytes for its size alone, although the format check allows 500,000. The square-lattice entry went from 240 kB to 169 kB by giving every column of a tensor its own step, coarser for bond states of small weight.

**Does it replace anything?** No. For QMBL's Shastry-Sutherland cells it says that at J = 0.6793 (their J is the square coupling, dimers 1) the infinite lattice is already outside the dimer phase.

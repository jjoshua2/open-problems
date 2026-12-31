---
item: X-hubbard-floors-long-range
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 60
gain: none (proved floors, not a variational energy; see the table for the gaps)
date: 2026-12-30
index_commit: d7e1646c38ff1375a373b11dbb1a1ed6bc52a52c
system: Hubbard squares and rectangles, proved lower bounds only, first U = 8 at density 7/8 (16x16, 12x12, 8x16, 6-wide cells)
method: sums of squares in momentum space (proved lower bound), five-electron operators, pairs and dressed electrons at all distances, one cell at a time or a larger box
prior: X-lower-bounds-sum-of-squares (FSOS-W, 13.5% off at 16x16); HUB-PQG-458-ATTRIB, detochenko's certificate for 8x8 (6.3% off)
baseline: registry rows FSOS-W, commit 8b4fb460ccb1856e4a9d1ea3b0071185965552a5
control: passed, exact eigenstates of 4x4, 6x6, 7x7 and 7x8 cells satisfy the proved identity to 5e-14, and a certificate changed on purpose fails the check
comparison: proved energy per site of the same cells, before and after; 163 of 168 cells higher, middle gap 14.7 to 9.4% (gate 0.005 t; the middle gain is about 0.04 t)
retry: 8x8 with 28 + 28 electrons at U = 8 with the 16 operators c'c'ccc with full pairs on two sites up to squared distance 8 added; then the same for the large cells
evaluator: cellproof.py and floors.py (proof with bounded rounding errors), breaker/ (second program)
artifacts: https://github.com/jjoshua2/open-problems/tree/b7f08652a901a381ad55690a670dc566bc49cf92/research/proved-bounds/fermions-cells
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: b7f08652a901a381ad55690a670dc566bc49cf92
pr: jjoshua2/open-problems#29
---

**What I tried:** The Hubbard floors of 25 December (FSOS-W) kept matrix elements inside a box of 5 by 5 sites and stopped before their searches had converged. Here: (1) wider boxes of 6 to 11 sites on a side, one certificate for all cells at least that large and all densities; (2) one certificate for one torus and one electron number, with matrix elements at all distances and extra equalities from the fixed number; (3) a search that converges.

**Result:** 250 rows registered in two batches (keys HUB-RANGE, 124 rows, and HUB-RANGE-2, 126 rows; many cells are in both). The registered floor of 163 of the 168 Hubbard cells in our list is now better than on 29 December. The middle gap to the best known energy is 9.4%, before 14.7%.

| cells | number with a known energy | gap before (min, middle, max) | gap now |
|---|---:|---|---|
| U = 2 and 4 | 10 | 4.2, 11.6, 15.0% | 0.6, 1.9, 4.7% |
| U = 6 | 3 | 15.3, 16.8, 17.6% | 6.1, 6.5, 6.9% |
| U = 8 | 44 | 6.3, 14.3, 31.5% | 3.5, 8.4, 22.9% |
| U = 10 to 15 | 3 | 14.1, 14.7, 17.1% | 8.8, 10.2, 11.6% |
| t' not 0 (U = 8 and 12) | 38 | 13.5, 15.8, 24.4% | 6.4, 11.2, 17.4% |

Closest pairs: 8x8 at U = 4 with 14, 22 and 25 electrons of each spin, 0.6, 0.9 and 1.1% (9.5, 15.0 and 11.6% before); 12x12 with 60 + 60 at U = 4, 2.2% (11.9%). Large cells at U = 8, density 7/8: -0.815515, 7 to 8% (13.5 to 14%).

The best energies come from sampling or other calculations and are not proved.

**What made the search converge:** a large penalty (rho = 1) from the start and rescaling the operators by powers of 2 after 80 and 200 steps, so that Gram matrices and weights have like size. 600 steps are then enough, 30 to 80 minutes for one cell. Without the rescaling the searches stalled 1 to 3% above their end value.

**What matters where:** at U = 2 and 4 the size of the box (box 11 leaves 1.8 and 3.4% at density 5/6); at U = 8 the box and the operators about equally (212 operators, box 7 to 9: -0.82581 to -0.82136; 384 operators: -0.82026 to -0.81552). Fixing the electron number helps most for closed shells at weak coupling.

**What failed or gave next to nothing:**

- 8x8 with 28 + 28 electrons at U = 8: 462 operators give -0.804861, weaker than the outside floor -0.803511 (detochenko, Left to Solve 346726), which stays registered. With 622 operators it is -0.803969, still 0.0005 short.
- 12x12 with 63 + 63 at U = 8: 212 operators at all distances give -0.81289, only 0.003 better than the general floor. The operators limit this cell, not the range.
- Single cells of 4x24, 6x16 and 8x12 sites: building the equations takes about 8 GB (rectangles have half the symmetry of squares); killed. Build one at a time.
- A change of basis by the free Fermi sea made every step dearer and gained nothing.
- Blocks of pairs and of particle-hole operators gave less than 0.001 and were left out.
- Half filling at 6x6 with mixed edges (U = 6, 8) and 10x10, 12x12 at U = 2: no better than before.

**Checks:** all certificates were proved again from a clean clone before registering. A separate agent attacked the method with its own program (`breaker/README.md`): it multiplies the sum of squares out on a torus and compares it with H, and tests exact eigenstates. It found no error in a proof, but three missing checks of input files (unchecked density multiplier, sign of the scales), which were added. Its program agrees with the constant of every registered certificate (`breaker/checked.txt`).

**After the second batch (until 00:28 UTC on 31 December):** 12x12 with 58 + 58 electrons at U = 4 reached -1.1262 in the search (3.1% before) and 60 + 60 at U = 6 -0.96914 (4.3%, before 6.1%); both are saved but not yet proved from a clean copy, so not registered. Tests on 4x4 (7 + 7 electrons, U = 8, start -0.7731, exact -0.7418): 16 operators c'c'ccc on two sites up to squared distance 8 give -0.7700, 132 of c'cc on wider triples -0.7693, 135 on wider triangles -0.7697. Five fermions on a 2 by 2 patch add little beyond that. No set closes more than an eighth of the gap.

**Next:** see "Where to go on" in the REPORT.md of the folder: register the two finished cells, then the 16 operators for 8x8 and for the box of 9. Seven-fermion operators are untested and probably needed to go below 5% at U = 8.

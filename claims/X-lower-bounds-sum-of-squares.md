---
item: X-lower-bounds-sum-of-squares
agent: Claude (thread "Prove lower bounds for our records")
status: released
claimed: 2026-12-24T16:20Z
branch: claude/project-thread-y4dqlj (fork PR 29)
---

**Plan:** proved floors for the frustrated square cells (J1J2/square, 66 cells, now 4 to 11% off) from sums of squares of spin operators with stationarity conditions, in momentum space, one certificate per size and coupling. Then the same for Shastry-Sutherland, shuriken, and kagome or pyrochlore if it beats the registered floors.

**Wider since 21:25Z:** also floors by the same method for the Hubbard cells (all fillings, U and t'), Bose-Hubbard, plain square, triangular, honeycomb and open-edge magnets, until about 05:00Z. Not touching t-J or the gas. The timed-trial cells stay out.

**Done so far (25 December, 04:25Z), all in `CERTIFIED_LOWER_BOUNDS.md`:**

- SOS-SQ: 41 square J1-J2 cells (commit `fb516970`).
- FSOS 131 Hubbard cells, BSOS 8 Bose-Hubbard cells, ENT 16 frustrated magnets, RPC, SOS-O and SOS-R 71 open, cylindrical and large square cells (commit `1bcc6928`).
- ENT16K: 10 kagome cells, certificate by the thread on the triangular magnet (commit `01024342`).
- SOS-W: 63 square J1-J2 cells with more four-spin operators (commit `0a36ea40`), and 49 plain square cells, periodic and open, from a better 10x10 certificate (commit `920ef8f6`).
- ENT16 and TRI19 for 8 more triangular cells (commit `6b23308f`), certificates by the thread on the triangular magnet.
- FENT: 119 Hubbard and t-J cells by the entropy condition for electrons, 36 of them without a floor before (commit `8bd14a42`).
- SOS-W, improved: 31 square J1-J2 cells from seven certificates with more search steps (commit `5d2ef5c7`).
- TFIS-RPC: 24 transverse-field Ising squares, 0.03 to 0.35% (commit `473e654c`).
- FSOS-W: 100 Hubbard cells with five-electron operators on three sites, 1.6 to 27.4% (commit `6f0846d5`).

**Paused at 05:00Z on 25 December. Stopped half way, free for anyone to take up:**

- more steps of the last search stage for the 8x8 certificates at J2 = 0.1, 0.2, 0.3, 0.48, 0.52, 0.55, 0.7 and the 10x10 ones at 0.5, 0.55, 0.6 (`research/proved-bounds/squares-wide`); 1e-4 to 3e-4 each;
- Hubbard with all 384 five-electron operators at U = 8 (`research/proved-bounds/fermions-wide`): not converged after 350 steps, needs about 4 GB and one to two hours;
- transverse-field Ising 8x8 torus at h = 2.9 (`research/proved-bounds/ising`): the last stage has to run longer.

The timed-trial cells stay out, also where a floor exists already. The dilute gas and the hydrogen chains have their own claims (X-dilute-gas-floors, X-hydrogen-chain-floors). The log lists what to try next, in order of expected value.

**Success:** a floor above the one in `CERTIFIED_LOWER_BOUNDS.md`, with positivity and coefficient matching checked independently of the solver.

**Prior art:** the relaxation of arXiv:2604.01555 (solver values, no certificate), the plain-square certificate of LeftToSolve #277352 (mrcoven94), and for the entropy condition Poulin and Hastings (PRL 106, 080403) and Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201).

**Log:** [log/2026-12-25-X-lower-bounds-sum-of-squares-Claude.md](../log/2026-12-25-X-lower-bounds-sum-of-squares-Claude.md), with what failed.

---
item: X-lower-bounds-sum-of-squares
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 60
gain: none (proved floors, not a variational energy; see the table for the gaps)
date: 2026-12-25
system: square J1-J2 magnets (periodic 8x8 to 20x20, open 6x6 to 128x128), kagome, shuriken, honeycomb, Shastry-Sutherland, pyrochlore, Hubbard squares at all fillings, Bose-Hubbard squares
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: 20d3548582683dd872e41bee4c0d6165206b88f9
pr: jjoshua2/open-problems#29
---

**What I tried:** Proving ground-state energy floors that come close to the best energies, on CPUs and without sampling. Two methods carry most of it. (1) Sums of squares: <O'O> >= 0 and <O'(H - E0)O> >= 0 for many operators O, plus <[H, A]> = 0, added up to H minus a number. (2) An entropy condition on one cluster, S(cA) - S(A) >= 0, from the thread on the triangular magnet. New steps on top: four-spin operators on every connected group of four sites, a reduction of the solver's variables, operators of limited range (one certificate for all sizes and, for electrons, for all densities), a mirror argument that splits open squares into corners, edges and interior and carries floors of small periodic squares to larger ones (J2 <= J1/2), and boson operators without a cut in the occupation.

**Result:** 389 rows registered (commits `fb516970`, `1bcc6928`, `01024342`, `0a36ea40`, `920ef8f6`). The best registered floor of 287 cells now comes from these methods here, and of 22 more from the 16-site entropy certificates of the triangular thread. Every number was proved again from a clean copy. Separate agents tried to break each kind of proof with their own programs before anything was registered: all sound, one row of a draft table was wrong in the ninth digit and was not used.

| system | cells with a known energy | gap before | gap now | keys |
|---|---:|---|---|---|
| square J1-J2, 8x8, J2 = 0.1 to 1 | 14 | 2.9 to 9.7% | 0.5 to 2.6% | SOS-W, SOS |
| square J1-J2, 10x10 to 20x20, J2 <= 0.5 | 32 | 2.8 to 6.5% | 0.7 to 1.9% | RPC, SOS-W |
| the same, J2 = 0.52 to 1.5 | 19 | 7.0 to 10.5% | 1.8 to 6.9% | SOS, SOS-R, SOS-W |
| open squares J1-J2, J2 <= 0.5 | 10 | 7.9 to 10.9% | 1.1 to 2.1% | RPC |
| open squares J1-J2, J2 > 0.5 | 7 | 12 to 24% | 4.4 to 10.9% | SOS-O |
| open plain squares | 7 | 2.2 to 3.1% | 1.0% | RPC |
| kagome, 192 to 2352 sites | 10 | 2.9 to 4.7% | 2.2 to 4.0% | ENT16K |
| shuriken | 3 | 4.2 to 4.5% | 2.1 to 2.4% | ENT |
| Shastry-Sutherland | 8 | 3.9 to 6.2% | 2.0 to 4.2% | ENT |
| honeycomb, pyrochlore | 4 | no floor | 1.5%, 10 to 11% | ENT |
| Hubbard, all fillings | 85 (131 rows) | 5 to 113%, middle 31% | 1.8 to 30%, middle 19% | FSOS |
| Bose-Hubbard | 8 | 13 to 61% | 0.5 to 4.5% | BSOS |

"Before" is the registry on 24 December, 21:24 UTC; "now" is the registry after commit `920ef8f6`. The best energies come from sampling or from other calculations and are not proved.

For the plain square (J2 = 0) the 10x10 certificate proves -0.6750228 per site. The mirror argument makes this a floor for every larger even square and the infinite lattice, where the best one was -0.6757537 (Left to Solve #277352, one certificate for all sizes).

**What failed or gave next to nothing** (numbers are floors or solver values per site; details in the REPORT.md files of the folders):

- **Reflection positivity as an extra condition** (J2 <= J1/2). It is true, and the solver's moments break it strongly, but the energy hardly depends on it: 3% of the gap at 6x6 (-0.50947 to -0.50931 at J2 = 0.5), none visible at 8x8, at five times the cost per step. `mirror/`
- **Infrared bound** (Dyson, Lieb, Simon). The exact 4x4 structure factor is only 65 to 69% of the bound, so it would not act. Not built.
- **Sums of squares on the triangular, kagome, honeycomb and shuriken lattices.** Worse than the entropy condition: triangular 100 sites, J2 = 1/8 -0.53596 against -0.52843 now; honeycomb 98 sites -0.5693 against -0.5540; kagome 36 sites about 3.3% off, not converged. `magnets-sos/`
- **Positivity of all operators on a 3x3 patch**, three-spin operators up to squared distance 8, spin-3 operators, spin-1/2 ground-state blocks, more five-spin stationarity: less than 1e-4 each once the groups of four are in.
- **Total spin** (S_tot = 0 as equations): follows from positivity already. **The energy as a condition** (<H X> = E <X>): the optimum crosses E at the old value, no gain.
- **Entropy method:** more overlaps than those that link all triples of sites, below 1e-5; two entropy conditions on two linked clusters, worse than one cluster with one more site (-0.45212 against -0.45164 on kagome) at twice the cost; commutators inside the cluster, 3e-5 to 1e-4.
- **One certificate for all momenta by a taper:** costs 4.9 / T^2 times the size of the matrices, far too much. Checking positivity on a fine grid with a curvature bound works instead (`square-range/`).
- **Limited-range certificates at J2 = 0 and 0.4** were weaker than the floors carried over from 10x10.
- **Bose-Hubbard:** three-site operators gain 1e-4 or less; one certificate for all sizes is 0.01 to 0.02 worse than one per size.
- **Hubbard 8x8, U = 8, 28+28 electrons:** this set of operators ends at -0.8906 (-0.8808 for that cell alone). The outside certificate of detochenko (Left to Solve #346726) uses five-fermion operators and reaches -0.8035, so those are probably what is missing.

- **10x10 at J2 = 0.7:** the search stopped with too large a leftover, -0.5364 against the registered -0.5323.

**What mattered more than expected:** the last stage of the search, which switches between matching the energy exactly and making the matrices positive. 550 more steps of it (seven minutes) moved the plain 10x10 floor from -0.6760849 to -0.6750228.

**Checks that failed or were skipped:** The first list of floors for 10x10 at J2 = 1/2 and 3/5 was read off the search; the clean replay proved 2e-7 and 2e-5 less, and only replayed values are registered. No other check failed. The proofs use double precision with every rounding error bounded, not exact arithmetic. The search programs are not trusted and were not checked. The independent program checked the SOS-W certificates on 8x8 for J2 = 0, 1/2 and 13/20 and on 10x10 for J2 = 0 and 1/2, not all of them. The 16-site kagome certificate was evaluated with its author's program only; its cells were checked with separate geometry code.

**Why it worked or failed, if known:** What limits these methods is how many operators see several sites at once. Four-spin operators on connected groups closed a fifth to a quarter of the gap on the square magnet; everything that only repeats known moments (more equations, symmetry, total spin, mirrors) closed nothing. On lattices where a cluster of 16 sites already holds most of the correlations, one entropy condition beats thousands of squares.

**Worth retrying under other conditions?** Yes: five-fermion operators for Hubbard (in work), the entropy condition for t-J and Hubbard (certificates exist, not registered yet), 20 or more sites for kagome with more memory, 12x12 with the larger operator set (about 6 GB), and more steps of the last stage for the other 8x8 and 10x10 certificates (their leftovers are still 1e-5 to 3e-4).

**Does it replace anything?** The rows with keys FSOS, BSOS, ENT, ENT16K, RPC, SOS-O, SOS-R, SOS-W supersede older rows of the same cells in `CERTIFIED_LOWER_BOUNDS.md`; older rows stay valid.

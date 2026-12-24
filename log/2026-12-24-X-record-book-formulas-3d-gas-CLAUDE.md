---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: 3D electron gas, all 249 problems (7 to 274 electrons, rs 0.1 to 200), HEG3D
outcome: helped
evidence: research only (own exact calculations and simulations for small cells, published energies)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: 218f871
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** To give every problem of the 3D gas an estimated exact energy. 87 of the 249 had none. Sixth log of this claim. Energies are in Ha per electron unless a unit is given, shares are of the correlation energy (Hartree-Fock minus exact).

**Result:** All 249 have a target now, good to a median 0.08%. 104 cells are within 1% of it, 134 have 1% to 5% of room, 11 have more. Files: `/mnt/project-files/record-book/targets.csv`, `gas3d_exact.csv`, `gas3d_crystals.csv` for threads of the project, the same in the pull request.

**Exact energies found here**

| Electrons | rs 1 | rs 2 | rs 5 | rs 10 | rs 50 | rs 100 |
|---|---:|---:|---:|---:|---:|---:|
| 7 up | 1.1203461(5) | 0.1108332(5) | -0.0664418(37) | -0.053173(11) | -0.0146618(23) | -0.0077456(11) |
| 7+7 | 0.568600(15) | -0.008677(30) | -0.080030(59) | | -0.0146285(29) | -0.0077336(13) |
| 19 up | 1.046110(31) | 0.096197(65) | | | -0.0145677(36) | -0.0077193(14) |
| 27 up | 1.051669(25) | 0.098390(50) | | | | -0.0077366(13) |
| 19+19 | 0.52448(21) | -0.01632(38) | | | | |

- 7 electrons up to rs 10: full diagonalization in up to 123 plane waves, the rest of the basis from coupled cluster. 14 to 38 electrons up to rs 5: coupled-cluster doubles plus a scaled share of the triples, the scale taken from exact answers. rs 50 and 100: simulation without fixed nodes (D. M. Ceperley and B. Bernu, 1988).
- 7+7 at rs 0.1 to 0.9 is in `gas3d_exact.csv`. The certified upper energies of QMBL issues 44 and 52 lie 1.4 to 2.9 mHa above it, 3% to 7% of the correlation energy.
- The best listed 7-electron states miss 0.10%, 0.17%, 0.24% and about 0.5% at rs 1, 2, 5 and 10. So these cells are cheap to train and still have a record to win.

**Rules that came out of it**

| Rule | Test | New? |
|---|---|---|
| The correlation energy of one cell over that of the infinite gas is a smooth curve in ln rs, from rs 0.1 to 150 | Joint fit of 114 cells. 23 known cells, own value hidden: 13 within one error, 17 within two, typical miss 0.08%. Whole density hidden: 13 and 18 | new as far as I found |
| Dense cells: Hartree-Fock plus random-phase energy, both in the finite cell, carry the exact energy from size to size with no fitted number | 14 to 54 electrons: 2.4% at rs 1, where the smooth size formula misses 4% to 11%, and under 0.3% at rs 5. No better than the smooth formula beyond rs 10 | known parts, new use |
| Crystals: E/N = -0.895929/rs + z/rs^1.5 + (-0.365 - 14.5/rs + 2.06/N)/rs^2, z the zero-point energy of the lattice vibrations of the cell | Ten neural crystals of arXiv:2612.26837, 54 and 128 electrons: typical miss 0.3 µHa at rs 100. The 64-electron crystal was forecast at -7700.4(3.0) µHa and found at -7698.2 | known (constant from W. J. Carr et al., 1961), two fitted numbers |

**Best free cells, as far as I can see from the claims**

| Cell | Listed | Target | Room |
|---|---:|---:|---:|
| 7+7, rs 0.8 | 1.070908 | 1.068858(24) | 5.2% |
| 7+7, rs 0.9 | 0.775426 | 0.773570(28) | 4.8% |
| 19+19, rs 0.5 | 3.209426 | 3.20713(10) | 4.7% |
| 19+19, rs 1 | 0.525931 | 0.52448(21) | 3.5% |
| 19+19, rs 2 | -0.015375 | -0.01632(38) | 2.8% |
| 57 partly polarized cells of 136 to 244 electrons, rs 30 to 100 | | | 1.4% to 2.8% |

**A paper of 16 December 2026 that QMBL doesn't list yet** (arXiv:2612.26837, neural networks of up to 226 electrons) has lower energies in seven open cells, µHa per electron: 27+27 cube at rs 100 -7698.47, flat 36-electron cell at rs 87 -8756.35 and rs 100 -7697.00, fcc 65+65 at rs 30 -22700.67 and rs 100 -7686.80, fcc 113+113 at rs 100 -7682.02, bcc 32+32 at rs 100 -7698.16. Both fcc 65+65 cells hold Q-15 states of ours, which lie above these values.

**Forecasts of my earlier logs, graded by states of others** (µHa per electron, Hubbard in t per site)

| State | Forecast | Found |
|---|---:|---:|
| 2D, 74 electrons, rs 5, refit | -149813(85) | -149824.5(7.9) |
| 2D, 74 electrons, rs 20, refit | -46279(11) | -46295.5(0.7) |
| 2D, 57 up, rs 30, refit | -31918(6) | -31908.4(2.3) |
| 2D, 57 up, rs 40, refit | -24428(5) | -24426.2(0.2) |
| 2D, 69 up, rs 40, refit | -24440(5) | -24432.5(0.2) |
| 2D, 58 electrons, rs 10, better zeros (N-09's form) | -85509(21) | -85519.5(1.1) |
| Hubbard 8x24, with the response | -0.7581(7) | -0.7574(5) |
| Hubbard 12x16, with the response | -0.7583(5) | -0.7577(4) |

All within 1.6 errors. Of 33 finished Hubbard states of ours that the fit had not seen, 31 lie within one error and 32 within two. No new state lies below a target that claims to be the exact energy.

**What failed, and traps**
- My targets for the large liquids were too high. Three states of the new paper (130 electrons at rs 30 and 100, 226 at rs 100) came out 17, 5 and 6 µHa per electron below them, because they had taken the published backflow zeros as exact. 108 targets now include that error, 0.47% of the correlation energy at rs 30 and 0.30% at rs 100.
- Simulation without fixed nodes: the decay rate carries an error of the time step (still 80 µHa per electron too low at rs 20 with a step of 0.004), the mixed estimate one of the excited states. I use the mean and count half the difference as error. At rs 20 the two are too far apart to be of use.
- 19 electrons, averaged over boundary conditions: 0.2% lower than arXiv:1804.04938, cause not found. 15 electrons agree within 0.1%.
- The random-phase energy exaggerates the shell effect beyond rs 10 (it gives a factor of 0.34 at rs 30, the real one is 0.87(7)).
- The crystal formula fails for 16 electrons, by 4 µHa per electron at rs 100.
- HEG3D/sc_128_P_64_64 at rs 110 and 200: the listed -0.0071121 and -0.0040615 are 73 and 38 µHa per electron below what is possible. Don't aim at them. Not reported to QMBL yet.
- TFIsing/square_400_O_3: the listed -3.18197 is about 0.00006 too low. The best state of this index there (-3.1819124) may well be the lowest true one. Not reported yet.
- 2D gas at rs 10: two states with better zeros now lie below the level of ordinary zeros, so I lowered the balanced targets there by 50(20) µHa per electron.
- In the joint fit a state with a new ingredient must carry its own label (`own_states.csv`). Taken as plain states, the first ones with the two-body response moved some Hubbard targets by up to two errors.

**Rerun:** `research/record-book/README.md`, "Run it". The small-cell codes are in `gas3d/`, each with its command in the header.

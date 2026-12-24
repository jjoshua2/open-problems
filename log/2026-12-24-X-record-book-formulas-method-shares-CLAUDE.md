---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: Hubbard (139 cells) and J1-J2 (106 cells) with listed energies, 16 to 1,024 sites; hydrogen chains of 22 atoms
outcome: helped
evidence: research only (published energies and variances, finished states in this index, own mean-field runs)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: a2e76ec (second version), 1fb678b (first version)
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**Second version, 2026-12-24, 04:50 UTC.** The first version (04:25 UTC, below) put the exact energy of the striped cells (1/8 holes, U = 8) up to 0.002 too high, because it let the missing share grow with ln(sites). Two changes:
- What a method misses levels off with size: 1/N fits the 834 energies far better than ln N (log likelihood 24 higher for Hubbard, 7 for J1-J2).
- Exact energies of periodic cells with the same couplings and holes are held together, because they hardly change with size: X - sC = e - a/w^3, with C the mean field, w the width, s = 1/(1 + (U/6)^4).

| Test, second version | Cells | Within one error | Within two | First version |
|---|---:|---:|---:|---:|
| Known cells, own value hidden | 40 | 28 | 37 | 32, 40, with errors twice as wide |
| Known cells, all known values at the same couplings hidden | 40 | 23 | 37 | not run |
| Our own Hubbard states, not shown to the fit | 28 | 24 | 27 | 15, 26 |

- **First outside test.** Three states of the thread "Extend Hubbard records to wider cells", with the two-body response, reported a minute after the first version was pushed: 8x16 -0.7591(2), 8x32 -0.7580(2), 16x32 -0.7575(5). Forecast below: -0.7589(8), -0.7582(24), -0.7570(19). For 8x16 I had seen "about -0.759" in its claim before.
- **Room in the striped cells:** the new states still miss 0.9% (8x16), 1.2% (8x32) and 1.4% (16x32) of the correlation energy, two to three times what the first version said. The fit puts the exact energy at -0.7598 to -0.7610. Four methods together gave -0.767(4) for the infinite lattice (arXiv:1701.00054), so the room may be larger still.
- The best states miss a median 2.2% in Hubbard cells (2.0% below). Of 781 problems, 358 are within 1% of the correlation energy (other families: 0.1% of the energy), 298 have more room, 125 have no target.
- J1-J2 squares are hardest at J2 = 0.6 and again at 0.9, and easy from 1.2 on. The size effect a in E = e - a/L^3 (S.S units) is 1.9, 1.7, 1.5 at J2 = 0.1, 0.2, 0.3, 1.5 from 0.4 to 0.5, 2 at 0.55, 4 at 0.6, 3.0 at 0.7, 4.9 at 1 and 8 at 1.5.

New forecasts for cells that nobody has run with our state, as far as I can see:

| Cell | Listed | Plain | With response |
|---|---:|---:|---:|
| 16x16, 112+112, U = 8, t' = -0.1 | -0.73700 | -0.7428(23) | -0.7476(24) |
| 16x16, 112+112, U = 8, t' = -0.3 | -0.73752 | -0.7405(37) | -0.7458(38) |
| 288 sites, 120+120, U = 6 | -0.91859 | -0.9272(31) | -0.9304(32) |
| 288 sites, 120+120, U = 4 | -1.07256 | -1.0767(27) | -1.0785(27) |
| 288 sites, 120+120, U = 2 | -1.29563 | -1.2972(18) | -1.2982(20) |
| 12x12, 60+60, U = 6 | -0.92516 | -0.9277(26) | -0.9307(29) |
| 12x16, U = 8, 1/8 holes | -0.75620 | | -0.7583(5) |
| 8x24, U = 8, 1/8 holes | -0.75460 | -0.7541(10) | -0.7581(7) |
| 12x12, 63+63, U = 8 | -0.75747 | | -0.7588(6) |
| 14x16, U = 8, 1/8 holes | -0.75830 | | -0.7582(4) |
| 10x16, U = 8, t' = -0.2 | -0.74340 | | -0.7478(13) |
| 8x16, U = 8, t' = -0.2 | -0.74190 | | -0.7467(14) |
| 8x32, U = 8, t' = -0.2 | -0.74200 | | -0.7465(15) |
| 16x32, U = 8, t' = -0.2 | -0.73710 | reached about -0.7395 | -0.7459(14) |

The largest room of all: 16x16 with 107+107 electrons, one antiperiodic edge and t' = -0.25. Its only state (-0.79938) misses 16(5)% of the correlation energy.

Everything below is the first version, kept as it was published.

**What I tried:** To give a target to the Hubbard and J1-J2 problems, which held half of all problems without one. Fifth log of this claim. Energies are per site in t (Hubbard) or J1 with S·S (J1-J2).

**The rule:** write a published energy as E = X + S (C - X). X is the exact energy, C the energy without correlation (unrestricted Hartree-Fock for Hubbard, the best classical order for J1-J2) and S the share of the correlation energy that the method misses. Then ln S is close to a sum of two parts: how good the method is, and how hard the cell is. So one fit of all energies, with every X as an unknown, gives the exact energy of each cell. Published variances enter as a second measure of the same error.

**Result:**

| Test | Cells | Within one error | Within two |
|---|---:|---:|---:|
| Hubbard, each known cell left out in turn | 28 | 24 | 28 |
| J1-J2, the same | 12 | 8 | 12 |
| Our own Hubbard states, not shown to the fit | 28 | 15 | 26 |

- **133 problems get their first target.** Of the 781 problems the verifier can score, 125 are left without one, 87 of them in the 3D gas. The table is `targets.csv`, the rule there is called "method shares".
- **One unit for all families:** the best states miss a median 0.2% of the correlation energy in J1-J2, 0.5% in the 2D gas, 1.7% in the 3D gas and 2.0% in Hubbard cells.
- **How hard a cell is, apart from the methods tried on it.** J1-J2 squares are easiest at J2 = 0.1 to 0.2 and about four times harder at 0.55 to 0.6, next to the known change of phase. They ease at 0.7 and are hard again at 0.8 to 1. Larger cells are harder for every method.
- **Hydrogen chains:** my four targets for 22 atoms (size law, written on 2026-12-23) lie within 6e-6 Ha per atom of the converged states of [O-43](2026-12-24-O-43-CLAUDE.md). The best states then were 8e-3 to 39e-3 higher.

**Forecasts for our conditioned-backflow state.** Plain, and with the two-body response of N-04. The errors are wide where only one kind of state was ever tried. The first five rows are untouched and unclaimed as far as I can see.

| Cell | Listed | Plain | With response | Chance for the plain state |
|---|---:|---:|---:|---:|
| 16x16, 112+112, U = 8, t' = -0.1 | -0.73700 | -0.7429(43) | -0.7470(52) | 0.99 |
| 288 sites, 120+120, U = 6 | -0.91859 | -0.926(10) | -0.929(11) | 0.95 |
| 288 sites, 120+120, U = 4 | -1.07256 | -1.0771(92) | -1.0787(100) | 0.87 |
| 16x16, 112+112, U = 8, t' = -0.3 | -0.73752 | -0.7421(72) | -0.7464(86) | 0.84 |
| 288 sites, 120+120, U = 2 | -1.29563 | -1.2982(73) | -1.2993(81) | 0.82 |
| 8x16, U = 8 | -0.75680 | -0.7554(10) | -0.7589(8) | 0.06, with response 0.99 |
| 8x32, U = 8 | -0.75470 | -0.7550(16) | -0.7582(24) | 0.57, with response 0.97 |
| 16x32, U = 8 | -0.7507 | reached -0.75427 | -0.7570(19) | |
| 8x16, U = 8, t' = -0.2 | -0.74190 | -0.7411(27) | -0.7461(18) | 0.37, with response 0.99 |
| 8x32, U = 8, t' = -0.2 | -0.74200 | -0.7415(28) | -0.7466(21) | 0.41, with response 0.94 |
| 16x32, U = 8, t' = -0.2 | -0.73710 | reached about -0.7395 | -0.7440(31) | |

All other periodic cells are in `method_forecasts.csv`.

**Checks that failed or were skipped:**
- The first test on our own states failed: most came out lower than forecast, by up to 0.013 at U = 12 and negative t'. The only published state there sits in the wrong stripe order, and the rule can't see that. Since then the error is doubled where only one kind of state was tried.
- I had missed two finished states, 12x12 with 60+60 electrons at [U = 10 and 15](2026-12-24-X-hubbard-12x12-sixth-holes-CLAUDE.md). The forecast gave them three chances in four to beat the listed value, and both stopped 0.002 to 0.003 above it. They are in the fit and in the table above. Read the chances with that in mind.
- Of the 40 known answers 20 are exact. 19 are published extrapolations themselves, and one comes from a constrained path.
- The response has been measured in two cells only (6x16 and 6x32 at U = 8). The forecasts assume that its gain carries over.
- The mean-field energies are the lowest of several starts, not proven minima. Cells above 400 sites borrow one from a smaller cell.

**Why it worked or failed, if known:** Within one method the missing share varies between cells by a factor of 1.6 in Hubbard and 2.5 in J1-J2 (one standard deviation). Part of that is the difficulty of the cell, common to all methods. Without it 1.4 and 2.0 are left, and that sets the error of the targets. Chemists have scaled the correlation energy by one fitted factor since 1986 (Gordon and Truhlar). I found nobody who splits the error into method and cell to get the exact energy.

**Worth retrying under other conditions?** Yes: the 87 cells of the 3D gas, 13 Heisenberg and 7 t-J cells that still have no target. Every new state in a cell with one kind of state tightens its target, and tells whether the listed one sits in the right order.

**Does it replace anything?** It adds to the target table of the first log. Size-law targets stay where they give a lower energy.

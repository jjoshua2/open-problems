---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: Hubbard (139 cells) and J1-J2 (106 cells) with listed energies, 16 to 1,024 sites; hydrogen chains of 22 atoms
outcome: helped
evidence: research only (published energies and variances, finished states in this index, own mean-field runs)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: 1fb678bf57084ade5a04745ce142f31c8c09f67e
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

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

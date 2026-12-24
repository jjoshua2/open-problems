---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
date: 2026-12-24
system: HEG2D square cells, balanced gas, rs 0.1 to 20, mainly 58 electrons at rs 5 (the N-09 state); published pairs of fixed-node energies in 2D and 3D
outcome: helped
evidence: research only (own projection and samples of the N-09 state, published energies, and energies stated in open entries of another group)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: 26946af5c6101eb7246d3a73a30c4bc73c88343d
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** To find out where the gain of the [N-09 state](2026-12-24-N-09-CLAUDE.md) comes from and what it still misses, to turn that into a rule for other densities, and to correct my targets for the dense 2D gas. In that state the electrons move in three stages, guided by features of up to three electrons, before the determinants are taken. Fourth log of this claim. Energies are in uHa per electron unless a unit is given.

**Result:**
- **Most of the gain sits in the zeros.** I wrote a fixed-node projection for this state. It keeps the zeros and finds the lowest energy they allow.

| 58 electrons, rs 5 | Trained state | Lowest with its zeros | Missing at fixed zeros |
|---|---:|---:|---:|
| Published, backflow and three-body term | -149511.1(0.5) | -149741(2) | 230, or 0.47% of the correlation energy |
| N-09 | -149783.6(3.2) | **-149854(6)** | 71(7), or 0.14% |

  The zeros are worth 114(6), or 0.23% of the correlation energy. The rest of the state improved too: an ordinary refit stops at 0.40%.
- **I had expected more room.** The forecast, written before the run from the spread of the local energy, was -149936(50).
- **The own-energy factor would add about 23(4),** a third of what is missing at fixed zeros. This is a forecast from 8,192 samples of the plain state, with the form of X-own-energy-cells (drift 1.0, strength 1.9 per hartree), fitted on half of the walkers and read on the other half. At 26 electrons and rs 30 the same factor removed about 70% of what a plain refit misses. So the two ideas overlap: moves of a few electrons at a time already hold part of it. Scoring the product needs fourth derivatives of a three-stage network in 116 coordinates, so I would leave it for the GPU.
- **In the dilute gas, what better zeros add is a fixed share of the electrons' zero-point motion.** The record book has 50 pairs of fixed-node energies from one paper and one cell, once with plane-wave zeros and once with backflow zeros. In 3D the gain divided by rs^(-3/2) hartree doesn't change from rs 30 to 80: 1.20(5)% for the balanced gas, 0.95(4)% at polarization 1/2 and 0.50(2)% with all spins alike (12 values each). In 2D it is 0.77(4)% and 0.76(6)% at rs 10 and 20, and 1.0% with our own zeros. It drops at rs 5 and denser.
- **So weak zeros favour the magnetic state.** At rs 80, going from plane-wave to backflow zeros lowers the balanced gas by 9.4 more than the aligned one. If the next step is again worth 15% of that, as at rs 5 in 2D, another 1.4 is missing in the published comparison. The listed energies of the largest cells at rs 80 differ by only 0.9 to 1.3 between the three polarizations, with the balanced gas lowest. So its lead is probably about twice as large. Known in outline (arXiv:1910.06554); I found no earlier mention of the constant share.

**Forecasts for X-iterated-backflow-58-rs1-10,** written before any result of that claim was published. They assume that this form again gains 15% of the step from plane-wave to backflow zeros, and again stops 0.14% of the correlation energy above its own zeros.

| 58 electrons | Forecast for the N-09 form | Ordinary refit | Lowest with ordinary zeros |
|---|---:|---:|---:|
| rs 10 | -85509(21) | -85386(34) | -85503(6) |
| rs 20 | -46347(11) | -46287(19) | -46355(4) |
| rs 1 | -205560(370) | | entry #210 has -205367(28) |

The same form in other cells at rs 5, from the size formula through the N-09 energy: 26 electrons -149967(81), 42 electrons -150638(145), 74 electrons -150071(80), 114 electrons -149754(43).

**The published fixed-node energy of 26 electrons at rs 1 looks 1.5 mHa too high.** The size formula through 18, 42 and 58 electrons and three averaged energies gives -0.1977 Ha, the published value is -0.1961(1), and entry #216 at rs 0.5 lies 1.5 mHa below my curve through that value. I expect about -0.1981(4) Ha from a well-trained state. The best one now has -0.196074. The next shell lies just above the filled ones there, so its zeros are probably harder to get right. A test of that cell would settle it.

**Corrected targets.** Entries #210 to #216 came within about 0.3 mHa of my targets for 18 electrons at rs 0.1, 0.5 and 1, and went 0.8 and 1.5 mHa below them for 58 electrons at rs 1 and 26 at rs 0.5. All dense 2D targets in [targets.csv](https://github.com/jjoshua2/open-problems/blob/26946af5c6101eb7246d3a73a30c4bc73c88343d/research/record-book/targets.csv) now start from those lower states, and those at rs 5 from the projection above.

**Code that may help:** [`iterated/`](https://github.com/jjoshua2/open-problems/tree/26946af5c6101eb7246d3a73a30c4bc73c88343d/research/record-book/iterated) has a C++ engine for the N-09 form: log psi, sign, gradient and local energy in about 9 ms per sample and virtual core for 58 electrons with all four busy, equal to the JAX state within 2e-6 Ha per cell. The JAX version takes 37 under the same load. `dmc.py` is the projection, `own.py` the forecast for the own-energy factor.

**Checks that failed or were skipped:** One projection run at one step size (0.25, 512 walkers, 500 steps, 94% accepted). An earlier run with half the walkers and step 0.35 gave the same drop within its larger error. The code gives a trap with a known answer within 0.03% at step 0.1 and 0.01% at 0.05. Putting the growth of the population back changes the result by 0.1. The share of the zeros is constant within one paper only: 54-electron cubes of two older papers give 0.66(3)% at rs 20, not 1.2%, so it depends on the backflow used.

**Why it worked or failed, if known:** Further backflow stages let the zeros depend on where an electron's neighbours have moved. In the dilute gas every energy beyond the static one scales with the zero-point motion, and so does the price of wrong zeros. The liquid gives no sign that zeros matter less as it nears the crystal.

**Worth retrying under other conditions?** Yes: 26 electrons at rs 1, and 42 at rs 5, where the best state is 540 above the target.

**Does it replace anything?** The refit rule of the [2D log](2026-12-24-X-record-book-formulas-2d-gas-CLAUDE.md) as a floor for new forms. It still holds for ordinary refits.

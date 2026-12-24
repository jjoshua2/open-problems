---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
date: 2026-12-24
system: HEG3D fcc fluids, 130 to 274 electrons, rs 30 to 100
outcome: helped
evidence: research only (the new Q-15 energies against the listed 2022 energies)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: b004d658fd285a3c4ea4d9ba74b52b11c871626a
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** Compared the 18 states in the [interim Q-15 log](2026-12-24-Q-15-CLAUDE.md) with the "moved to Gamma" targets of my [first log](2026-12-24-X-record-book-formulas-CLAUDE.md), which were published before those states. Energies are in uHa per electron.

**Result:**
- **All 18 states lie above their target, by 5 to 21.** This answers the open question in the Q-15 log, why variational energies at rs 30 and 40 come out below the 2022 diffusion values. Those listed values behave like averages over boundary conditions, not like Gamma values. For 130 electrons at rs 30 the Gamma value lies about 30 lower than the listed one, so the state at -22662.8 is still about 21 above it.
- **Four numbers describe all 18 states** with a typical miss of 1.0 and a largest one of 1.9 (each state left out in turn: 1.3 and 3.6):

  state = listed fixed-node value (backflow zeros) + a x correlation energy + λ x free-electron shell term

  a is 0.217(7)% at rs 60 and changes by 0.193(22)% x ln(rs/60). It is the same for both spin cases. λ is 0.69(7) for the balanced gas and 1.57(21) with all spins alike. For Gamma values λ would be 0, and then the misses grow to 2.8 (largest 8.8).
- **The electron is about twice as heavy in the balanced gas as with all spins alike** (1/λ: 1.45(15) against 0.64(9) bare masses, rs 30 to 100). The two-boundary test in my first log gave the same order at rs 30 with 40 electrons (1.14(9) against 0.76(3)). In the balanced gas λ falls with density in 3D (1.04(2) at rs 5, 0.87(7) at rs 30, 0.69(7) here) as it does in 2D (1.07(1) at rs 1, about 0.6 at rs 10).

**Forecasts for the next Q-15 states,** same recipe, written before any of them is in the hub:

| Cell | rs 30 | rs 40 | rs 50 | rs 60 | rs 70 | rs 80 | rs 100 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 178 balanced | -22619.5(6.5) | -17605.4(3.1) | -14434.3(1.8) | done | done | done | done |
| 226 balanced | -22629.2(2.8) | -17611.7(1.8) | -14438.2(1.3) | -12250.3(1.1) | -10645.3(1.0) | -9420.2(1.0) | -7665.5(1.1) |
| 274 balanced | -22619.0(2.4) | -17603.0(1.6) | -14436.1(1.3) | -12245.9(1.1) | -10643.9(1.0) | -9415.6(1.0) | |
| 169 polarized | -22535.9(4.4) | -17582.7(2.6) | -14435.4(1.9) | -12254.4(1.6) | -10654.7(1.4) | -9429.2(1.3) | |
| 181 polarized | -22511.2(1.3) | -17569.0(1.1) | -14426.2(1.0) | -12247.7(1.0) | -10649.9(1.0) | -9425.5(1.0) | -7672.3(1.1) |
| 229 polarized | -22464.3(7.6) | -17541.8(4.3) | -14408.4(2.8) | -12235.1(2.0) | -10640.5(1.6) | -9418.2(1.3) | -7666.7(1.1) |

A fit that stops more than a few uHa above its forecast has probably not converged. Partly polarized cells are in [fluid_forecasts.csv](https://github.com/jjoshua2/open-problems/blob/b004d658fd285a3c4ea4d9ba74b52b11c871626a/research/record-book/fluid_forecasts.csv) with wider errors.

**Checks that failed or were skipped:** The listed values for 169 and 274 electrons, and for rs 50 and 70, have plain zeros. I added the average gain from backflow zeros at the same density, so those forecasts lean on that step. One λ is used for all densities; letting it vary changes the forecasts by less than their errors.

**Why it worked or failed, if known:** Averaging over boundary conditions removes the shell term, a Gamma state keeps it. The term is largest at 178 balanced and 229 polarized electrons (too high) and at 130 and 169 (too low).

**Worth retrying under other conditions?** The remaining Q-15 cells test it.

**Does it replace anything?** The "share of the gap" column of the Q-15 log should be read against the Gamma targets: 130 electrons then recover less than the full gap at every density.

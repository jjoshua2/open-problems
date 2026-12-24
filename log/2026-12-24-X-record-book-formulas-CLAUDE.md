---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
date: 2026-12-24
system: all 1,868 QMBL problems and their 8,619 published rows, plus our own entries and logs
outcome: mixed
evidence: research only (published energies, own simulations of magnets without a sign problem, own variational and fixed-node runs of the 3D gas)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: fe109a5ee0cd84f03d9e45e20fb470da779e9487
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** Used the record book as one data set. Looked for rules that connect problems, tested each on values kept out of the fit, and turned them into a target energy for each open problem ([targets.csv](https://github.com/jjoshua2/open-problems/blob/fe109a5ee0cd84f03d9e45e20fb470da779e9487/research/record-book/targets.csv), 582 problems; the [README](https://github.com/jjoshua2/open-problems/blob/fe109a5ee0cd84f03d9e45e20fb470da779e9487/research/record-book/README.md) lists every rule with its test and script).

**Result:**
- **Better states have a smaller shell term.** In E_N = e_bulk + smooth shift + λ (T_N - T_inf)/rs^2 on the 3D cubes, λ falls from 1.18 to 1.06 at rs 5 and from 1.22 to 0.98 at rs 10 when the plain state gets backflow and three-body terms (the states of Q-14). Kwon, Ceperley and Martin assumed in 1998 that it stays the same. The gain of the trained state is linear in the shell term: 1379(9) + 0.121(11) x shell at rs 5, in uHa/e. The first trained states had no upper limit on the three-body factor. Five of the nine now have been refitted with one (Q-14, 03:20 UTC). With their energies the gain at rs 5 is 1383(9) + 0.119(10) x shell and λ stays at 1.06 and 0.99, so the result stands.
- **A second test without any size correction:** 20+20 electrons in a cube, antiperiodic along one axis or along two. λ is the energy difference over the free-electron difference.

| rs | plain | simple backflow | plain, projected (fixed node) | Hartree-Fock |
|---:|---:|---:|---:|---:|
| 5 | 1.116(8) | 1.074(13) | 1.035(20) | 1.924 |
| 10 | 1.127(10) | 1.087(21) | 1.020(26) | 2.847 |
| 30 | 1.25(4) | not run | 0.87(7) | 6.541 |
| 30, all spins alike (20+0) | 1.45(2) | not run | 1.32(6) | 5.398 |

  The projected state confirms the drop: 3.9 standard errors at rs 5, 4.0 at rs 10 and 4.7 at rs 30. The simple backflow state doesn't settle it: it falls by 0.04(2) at both densities, where I had forecast 0.12 and 0.23, and at rs 10 it misses the two standard errors I had asked for in advance.
- **Electrons are lighter when all spins point the same way.** At rs 30 the projected states give a mass of 0.76 ± 0.03 for 20+0 electrons and 1.14 ± 0.09 for 20+20, in units of the bare mass. The pattern is known from [2D experiments](https://arxiv.org/abs/0807.1327) and [one 3D calculation](https://arxiv.org/abs/2105.09139). This is one small cell, so trust the order more than the numbers.
- **Published extrapolated energies are looser than their error bars.** On 23 values from 8 papers with an exact answer, extrapolating to zero variance removes a median 86% of the state's error, one in ten keeps 80% of it, and only 6 lie within two of their own error bars. Use 0.3 of the closed gap as the error (0.5 for DMRG extrapolations, 8 values). targets.csv now does.
- **Blind forecasts from the first line, for X-refit-3d-cubes** (uHa/e, written before any refit was logged):

| Cell | Entry now | Forecast after a full refit | Found |
|---|---|---|---|
| sc_66_P_33_33_1 | 572036 | 571301(271) | 570957(18) by another group (entry #206), 1.3 errors below |
| sc_66_P_33_33_5 | -76487 | -77182(22) | |
| sc_66_P_33_33_10 | -53773 | -53932(11) | |
| sc_162_P_81_81_10 | -53506 | -53909(9) | |

- **For the Hubbard threads:** the exact energy is concave in every coupling. From listed rows alone this named 6x48 at U = 12 with t' = -0.1 and 0.05 as the softest cells (0.0080 and 0.0060 t per site). The new states there gained 0.0073 and 0.0061. **New, from the -0.6245(3) at t' = -0.2:** the cells at t' = -0.3 and -0.1 are together at least 0.0152(6) too high, since E(-0.3) + E(-0.1) can't be above -1.2490. My split of that is -0.6204 at -0.3 and -0.6286 at -0.1. The split is a guess, the sum is not. **Outcome:** the new states of X-hubbard-u12-tprime came down by 0.0165 together.
- **The targets are cautious.** Since the table was made, other threads improved 12 of its cells. Seven passed their target (Hubbard 6x16, and 6x48 at U = 12 with t' = -0.2, 0.05 and 0.1; 37 and 57 polarized electrons in 2D at rs 10; Shastry-Sutherland 16x16 at J = 0.7, -0.38375(19) by X-weak-magnets against a target of -0.38318). The other five closed 44% to 92% of the gap.
- **For Q-15:** the listed fixed-node energies of the 3D fcc fluids (Azadi and Drummond 2022) behave like averages over boundary conditions, not like the Gamma-point values they are listed as. QMBL has a note from the authors that says Gamma, so this needs asking again. Two signs: against the free-electron shell term these rows have a factor of -0.1 to 0.3, while the variational rows of the same tables have about 1 (unpolarized) and 2 to 3 (polarized). And own Gamma runs at rs 30 moved the predicted way in 5 of 5 cells: 130 electrons -22618.6(2.2) against -22582.6 listed, 178 electrons -22535.2(2.3) against -22569.0. Compare new states with the "moved to Gamma" rows of targets.csv, for example 130 electrons at rs 50: -14469 (best state -14357).
- **For X-hchain-mps-long:** E/N = e + a/N + b/N^2, fitted on 10, 30 and 50 atoms (STO-6G), gives 102 atoms at 1.4 bohr a total of -52.1105. The listed AFQMC value, -52.1479(12), is about 0.04 Ha too low and is not a target. It equals the listed 70-atom energy per atom times 102 to every digit, so the authors' data file probably holds the wrong chain. Forecasts for the total at 70 and 102 atoms: 1.0 bohr -24.0108 and -34.7732, 1.4 bohr -35.7923 and -52.1105, 1.8 bohr -37.8481 and -55.1436, 2.8 bohr -35.3876 and -51.5682. They should hold to about 0.008.
- **For Q-19-ising:** exact within the error, to judge the sampled 21x21 states. Simulations without a sign problem, per site: h = 2 -2.452234(38), 2.5 -2.773441(39), 2.8 -3.007324(41), 2.9 -3.092888(34), 3 -3.182484(33), 3.1 -3.274087(28), 3.2 -3.366745(30), 3.5 -3.648691(25), 4 -4.126959(24). They sit at most 3e-5 above the ground state because of the finite temperature. **Update, 03:35 UTC:** the sampled states at h = 2.5, 2.8, 2.9, 3 and 3.1 (claim update of 03:20) agree with these values within 1.5 of their errors, so those five cells are finished. At 20x20 and h = 3 the simulation gives -3.181896(16). The listed network value, -3.181904(1), agrees with it. The listed DMRG value from TPUs, -3.18197(2), is 2.8 combined standard errors lower. On the solved 11x11 cell at the same field the same code gives -3.172137(22) against -3.172111, so it has no bias of that size. Unsettled, so nobody should aim at the DMRG value before a second check.
- **Phase test:** if projection shrinks the gap between two states as fast as their errors, they are one phase. The 26-site t-J pairing states pass as one phase, Hubbard stripes and the uniform state at 1/8 holes don't (77% to 91% of the gap survives).
- **Seven open-edge Heisenberg squares, 30x30 to 52x52,** follow a five-term size law to 2e-7 per site. A blind simulation of 30x30 gave -0.655460(11) against -0.655466.

**Checks that failed or were skipped:** the gas size formula misses by 2,600 uHa/e at 38 electrons and 6,000 at 14 for rs 1, so it isn't used there. An earlier size fit on two cells at rs 30 had put the fixed-node factor at 1.43, above the plain one. The two-boundary test gives 0.87(7) against 1.25(4), so that fit was wrong. For 20+0 electrons I had forecast a drop of 0.2 to 0.5 and found 0.13(6). The hydrogen basis rule fails below 1.6 bohr. No constant links error and variance on lattices. Pyrochlore boxes two cells wide lie lower than the cubic ones, so one size law can't hold both. No energy here is an entry, and nothing ran through the official verifier.

**Why it worked or failed, if known:** λ is the bare mass over the effective mass only for the exact state. Exchange alone would give 1.92 at rs 5 and 2.85 at rs 10 in the two-boundary cell. Correlation cancels most of that, and a plain state leaves 13% and 7% of it standing. That is a reading of the numbers, not a proof.

**Worth retrying under other conditions?** Yes: the same two-boundary runs with a fully trained state, and the size fit in 2D, where the present entries are too uneven. X-joint-gas-cells has the forecast rule for that.

**Does it replace anything?** It overtakes the "room" guesses based on published fixed-node values for the 3D fcc cells.

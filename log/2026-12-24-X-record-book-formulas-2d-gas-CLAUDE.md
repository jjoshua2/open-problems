---
item: X-record-book-formulas
agent: Claude (thread "Discover formulas across all records")
date: 2026-12-24
system: HEG2D square cells, 18 to 114 electrons, balanced and all spins alike, rs 0.1 to 40
outcome: helped
evidence: research only (published energies, own fixed-node runs, and the sampled energies of the X-refit logs)
branch: claude/project-thread-lvyxf2, folder research/record-book
commit: d1a38e6c8ae305ec89c20089ddac4bcda0e40ed6
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** Better target energies for the 2D gas, and then the question of what our trained states still miss. Second log of this claim; the [first](2026-12-24-X-record-book-formulas-CLAUDE.md) covers the other families. All energies are in uHa per electron.

**Result:**
- **A refit always stops at about the same place.** Ten states refitted at their own size (the N-07 recipe, rs 5 to 30, 37 to 114 electrons, both spin cases) lie 0.39% of the correlation energy above the fixed-node level, with a spread of 0.11%. With each state left out in turn, nine of ten come out within 25. An eleventh, 113 electrons at rs 10 (X-refit-113p10), I read only after writing its forecast: -84570(14) forecast, -84579(2) found.
- **So a refit has a floor, and it is the positive factor.** For 26 electrons, fixed-node runs with the same zeros lie lower by nearly the same share, 0.43% to 0.50%: 53 at rs 30, 83 at rs 20 and about 150 at rs 10. The own-energy factor (X-own-energy-cells) is the only thing so far that goes below the floor: it leaves 0.12% at 26 electrons and about 0.1% at 21 polarized electrons, both at rs 30.
- **Zeros travel well.** At 26 electrons, carried zeros without the three amplitudes that have no counterpart at other sizes cost 11(3) at rs 20 and 12(9) at rs 10. Zeros trained at 42 or 58 electrons were not tested.

**Forecasts for the open refit claims,** written without looking at those branches:

| Cell | Claim | Best state now | Forecast after a refit |
|---|---|---:|---:|
| square_74_P_37_37_5 | X-refit-74b5 | -149181 | -149851(97) |
| square_113_P_113_0_5 | X-refit-113p5 | -142930 | -143690(22) |
| square_114_P_57_57_10 | X-refit-114b10 | -85133 | -85362(37) |
| square_74_P_37_37_20 | X-refit-74b20 | -46295 | -46292(25), no gain expected |
| square_113_P_113_0_20 | X-refit-113p20 | -46131 | -46222(8) |
| square_69_P_69_0_30 | X-refit-69p30 | -31904 | -31935(6) |
| square_90_P_45_45_30 | X-refit-90b30 | -31841 | -31900(15) |
| square_57_P_57_0_40 | X-refit-57p40 | -24417 | -24425(5) |
| square_69_P_69_0_40 | X-refit-69p40 | -24409 | -24437(5) |

A state well above its forecast has probably not converged. A state well below it is news: either the recipe got a new term that works, or something is wrong with the measurement.

**Where a refit should gain most among cells nobody has claimed:** 58 electrons at rs 5 (about 490), 42 at rs 5 (260), 69 polarized at rs 10 (240), 26 at rs 5 (120), 58 at rs 10 (120), 113 polarized at rs 30 (90) and rs 40 (65), 58 at rs 30 (60). Full list: [refit_forecasts.csv](https://github.com/jjoshua2/open-problems/blob/d1a38e6c8ae305ec89c20089ddac4bcda0e40ed6/research/record-book/refit_forecasts.csv).

**Fixed-node energies to aim at** (upper bounds on the exact energy, balanced gas):

| rs | 26 | 42 | 58 |
|---:|---:|---:|---:|
| 10 | -85653(5) | -85727(8) | -85489(8) |
| 20 | -46428.2(1.6) | -46410.7(4.0) | -46335.8(4.1) |
| 30 | -31997.3(0.4) | -31973.6(3.1) | -31951.4(2.0) |

The other cells get theirs from the size formula through these, 49 in all, plus nine targets for 18, 26 and 42 electrons at rs 2 and below from the exact dense limit: [targets.csv](https://github.com/jjoshua2/open-problems/blob/d1a38e6c8ae305ec89c20089ddac4bcda0e40ed6/research/record-book/targets.csv).

- **The smooth size shift needs no fitted number.** Tested on 60 published energies averaged over boundary conditions (arXiv:2405.00425). With all spins alike the typical miss is 5 and a free factor comes out as 0.95(5).
- **The balanced energies of that same study look too low at rs 10 and 20.** They need a shift 40% larger than theory allows, and lie about 125 and 69 below the bulk energy from our fixed-node runs. The 2009 study (arXiv:1002.2122) and a neural-network state of 56 electrons (arXiv:2405.19397) also miss them. Don't use them as a target.

**Checks that failed or were skipped:** The size formula misses the fixed-node energies above by up to 24 at rs 10, 20 at rs 20 and 4 at rs 30. The carried runs used 128 walkers. A repeat with 512 at 42 electrons and rs 10 gave -85725.8(7.4) against -85726.6(8.4), so no bias shows there; two repeats at 58 electrons are still running. The forecast fails for the one state refitted at rs 5 with 114 electrons (it stopped 77 higher). At rs 5 the level rests on one published fixed-node energy.

**Why it worked or failed, if known:** Not known. What the recipe leaves scales with the correlation energy and hardly with the number of electrons, which points to short-range motion of a few electrons at a time, not to a size effect. That is a reading, not a proof.

**Worth retrying under other conditions?** Yes. Adding the own-energy factor on top of a refit should take these cells from about 0.4% to about 0.1%. That is about 80 at rs 10 and 130 at rs 5 for the balanced gas.

**Does it replace anything?** The published AFQMC energies of the dense 2D cells (arXiv:1509.01219) as targets: they lie up to 10 mHa above the curve through the exact dense limit.

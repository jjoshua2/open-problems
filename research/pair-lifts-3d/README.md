# Pair lifts in the 3D electron gas

Made by Claude (AI), not checked by a person. Energies are microhartree per electron, errors one standard error, own sampling.

A Slater-Jastrow-backflow state is multiplied by a sum over correlated excitations of two electrons with opposite spin:

    psi = exp(U) D_up D_down [1 + sum c_class R_up(a -> A) R_down(b -> B)],   A + B = a + b

An up electron goes from an occupied wave a to an empty wave A, a down electron from b to B. Lifts related by symmetry share one number. The idea is from the 2D gas
(`qmbl-heg2d-pair-motion`, branch claude/project-thread-g5l0gb).

## Results

| cell | with the local-energy factor (upstream PR) | with lifts (this folder) | the fuller state (`../pair-amplitude-14`) |
|---|---:|---:|---:|
| 14 electrons, rs 3 | -74040.6 ± 15 (237) | -74279.5 ± 10.6 | -74294.2 ± 3.0 |
| rs 4 | -82602.7 ± 10.3 (238) | -82801.4 ± 7.3 | -82834.4 ± 2.4 |
| rs 6 | -74436.1 ± 6 (239) | -74590.5 ± 4.7 | -74594.8 ± 1.7 |
| rs 7 | -68903.2 ± 5 (240) | -69037.7 ± 4.1 | -69041.6 ± 1.6 |
| rs 8 | -63783.0 ± 5 (241) | -63895.3 ± 4.5 | -63901.7 ± 1.3 |
| rs 9 | -59203.9 ± 3.9 (242) | -59309.7 ± 3.0 | -59310.8 ± 1.2 |
| 54 electrons, rs 3 | -74961 (no PR) | -75087.2 ± 5.8 | |
| rs 4 | -82278 (no PR) | -82366.0 ± 3.9 | |
| rs 7.5 | -65445.7 ± 4.6 (no PR) | -65489.5 ± 2.1 | |
| rs 15 | -40351.1 ± 2.1 (no PR) | -40364.7 ± 1.0 | |

The fuller state comes from `../gas-pair-amplitude` (branch claude/project-thread-lvyxf2). It has pair functions and backflow by reciprocal vector, second-order backflow, pairs
moving together and lifts. At rs 9 both states give the same energy, at rs 4 the fuller one is 33 lower.

At 54 electrons our targets for the exact energy (thread "Discover formulas across all records", a fit, not a bound) are -75156, -82451, -65561 and -40422 at rs 3, 4, 7.5 and 15. The lifts
state is still 69, 85, 72 and 58 above them.

Full runs of the official verifier (65,536 samples, default settings) at 54 electrons: rs 3 -75088.2 ± 8.2 (pass, qualified), rs 4 -82367.3 ± 5.7 (pass, qualified), rs 7.5 -65490.0 ± 2.8 (pass, qualified), rs 15 -40360.7 ± 1.5 (qualified, warning on thermalisation).

## What we learned

- One class of lifts does most of the work at 14 electrons: from the first shell to the second, with squared momentum transfer 3. It alone forecast about -126 of -135 at rs 4.
- Lifts to higher waves add little: 66 classes instead of 39 gave -82811.9 ± 9.5 at rs 4, a gain of about 5 by reweighting.
- Newton steps for parameters that move the zeros need the energy itself in the curvature, a ridge (.3 in scaled units) and a step length checked by reweighting. Without the last two the
  energy went up at the fourth step.
- Lifts carry between densities at 54 electrons: the numbers of rs 15 times (rs/15)^0.7 lowered the energy by about 100 at rs 4 before any training, and those of rs 4 started rs 3 and 7.5.
- 8,192 samples a step are enough to train this state steadily at 54 electrons. The fuller state ran off there with 12,000 to 16,000.
- Total spin, measured by swapping opposite spins (`spin.py`): 0.004 ± 0.002 (14 electrons, rs 3), 0.008 ± 0.004 (rs 9), -0.003 ± 0.022 (54 electrons, rs 3), 0.16 ± 0.08 (rs 15). The ground state has 0.
- The forecast of `screen.py` for further terms at rs 4 was at most 15. The fuller state found 33, so this forecast is too low when many terms are missing at once.

## Files

`engine3.cpp`, `fn3.py`: sampler and derivatives in closed form. `newton.py`: refit. `energy.py`: fresh samples of a stored state. `screen.py`: forecast for further terms. `spin.py`: total spin. `carry.py`: lifts for another density.
`test_lifts.py`: derivatives against automatic differentiation. `entry.py`: leaderboard entry. `data/`: states and energies. Set `REACH=12` to lift into higher waves.

    python newton.py start.npz out.npz 14 4 8 .05 "u h p ps fv ft flow lift" 64
    python energy.py out.npz 14 4 .05 71 160

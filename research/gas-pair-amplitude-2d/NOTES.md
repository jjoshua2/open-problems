# Two-dimensional gas: the state from theory, first version (2026-12-24)

Made by Claude (AI), not checked by a person. The cap on the three-electron terms (`../gas-pair-amplitude`, 24 December) is not in this engine yet: run `crowd` before trusting a cell above 54 electrons.

Copy of `../gas-pair-amplitude` (engine, theory, collective) with one more lattice name, `sq`: a square cell. Three components are kept, all z = 0 and all G_z = 0, so that determinants, backflow, tensors
and lifts work as they are. The 3D lattices still give the old numbers (regression sc 7 7: 1e-10).

## What depends on the dimension
| | 3D | 2D |
|---|---|---|
| cell edge (units of rs) | (4 pi N / 3)^(1/3) | (pi N)^(1/2) |
| pair potential v(q), times rs | 3 rs / (N q^2) | 2 rs / (N q) |
| slope of the pair function at contact, unlike and like | 1/2, 1/4 | 1, 1/3 |
| transform of the contact term times the density | 3 r sin(qr)/q | 2 r J0(qr) |
| Laplacian of the contact term | f'' + 2 f'/r | f'' + f'/r |
| kF (balanced) | 1.919 | 1.414 |
| Ewald sum, `geom.hpp` | 4 pi / G^2 exp(-G^2/4k^2) | 2 pi / G erfc(G/2k), self-energy -2 k/sqrt(pi), background -2 sqrt(pi)/(k A) |

Moves, starts and random directions leave z alone (`dim` in `geom.hpp`, `flat` in `curv.hpp`).

## Three changes of the theory that 2D asked for (all three can go back to 3D)
1. **Range F of the contact term** -F exp(-r/F): 0.4 was fixed before. Now ln(F/0.4) is a number of the state (`F type 0 value`, with its derivative in the engine), and theory gives it from the r^3 term of
   the pair function: 1/(6 F^2) = 3/R^2 + a rs^2 + b k^2, R: radius of the window, k^2: mean square of the relative momentum; (a, b) = (1/9, 1/9) unlike, (1/270, 1/30) like in 2D; (1/72, 1/18), (1/720, 1/45) in 3D.
2. **Tail in `repel`**: W = |grad u|^2 was summed over the waves of the list only, which made the factor 1 - W/V wrong for the longest wave vectors. Now the contact term goes on beyond the list.
3. **More waves**: the cusp is sharp compared with 1/kF, q^2 of the pair function up to 28 kF^2 instead of 17.

## Checks
- `engine/test sq 9 9 1.0 3 8` and `sq 5 5 1.0 3 5`: gradient 5e-6, Laplacian 1e-8 relative, all parameter derivatives 1e-7 or better.
- Potential energy of random positions (10, 18, 26, 58 electrons) against `qrec_verify.continuum.Ewald`: equal to 5e-9 Ha. Madelung constant xi L = -3.900265.
- Hartree-Fock with plane waves (Ha per electron): 18 e rs 1 -0.1624381, rs 2 -0.1975743; 26 e rs 1 -0.0863992, rs 5 -0.1005599; 42 e rs 5 -0.1032439; 58 e rs 1 -0.0946828, rs 5 -0.1002220.

## Ranges (units of (2 pi/edge)^2; kF^2 = N/(2 pi) in these units)
q^2 of U and Y 28 kF^2, S and T 4.2 kF^2, lifts 2.8 kF^2, three-electron terms 2.1 kF^2: 18 e "81 12 8 6", 26 e "117 18 12 9".

## Commands
    cd engine && make test energy matrices pairdiff dump
    theory/derive.py sq 9 9 1 out.txt 81 12 8 6 like=12
    engine/energy sq 9 9 1 81 81 12 12 6 8 out.txt 60000 3                      # E, error, var/N
    engine/pairdiff sq 9 9 1 81 81 12 12 6 8 a.txt b.txt 4000 3                  # E_b - E_a
    collective/density.py sq 9 1 out.txt corrected.txt                          # one number, c = 0.17, see below
    collective/cell.sh sq 9 1 "81 12 8 6" folder 12000                           # theory state, forces on about 48 collective changes, one step
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 for one core; 18 e: about 5 ms per sample with derivatives.

## Results (Ha per electron)
"Theory": nothing trained. "Step": one step in 48 collective numbers from forces measured in the same cell (`collective/cell.sh`); its gain is the difference of two states measured with `pairdiff`.
| cell | ranges | theory | step gains, measured | forecast (by halves) | theory + step | best known | target |
|---|---|---|---|---|---|---|---|
| 18 e, rs 1 | 81 12 8 6 | -0.25819(19) | -0.00028(10) | -0.00024(5) (-0.00023) | -0.25847(22) | -0.25867766 | -0.25876567 |
| 18 e, rs 2 | 81 12 8 6 | -0.27174(12) | -0.00029(4) | -0.00036(6) (-0.00034) | -0.27203(13) | -0.2721684 | -0.27382 |
| 26 e, rs 1 | 117 18 12 9 | -0.19751(24) | +0.00012(21) | -0.00069(12) (-0.00053) | no gain seen | -0.1961(1), fixed node, published | about -0.1981(4) |
| 26 e, rs 5 | 117 18 12 9 | -0.14875(8) | -0.00085(6) | -0.00146(29) (-0.00138) | -0.14960(10) | -0.14967768 | -0.15003778 |
| 18 e, rs 5 | 81 12 8 6 | -0.15148(8) | not measured | -0.00072(13) (-0.00071) | | not in the record book | |
| 58 e, rs 1 | 258 39 18 15 | -0.20465(33) | | | | -0.20562147 | -0.20572136 |

So theory alone is 1.0(3) mHa (0.9%) above the best state at 58 e, rs 1, 1.0(2) mHa (2%) at 42 e, rs 5, and for the smaller cells about 0.5 mHa (0.5% of the correlation energy) above the best state at rs 1, 0.4 mHa (0.6%) at rs 2 and 0.9 mHa (1.9%) at rs 5; 3D theory misses 0.2% at rs 1. At 26 e, rs 1, it is already
1.4 mHa below the published fixed-node energy. One step reaches the level of the best states at rs 2 and rs 5 within its error. At 26 e, rs 1, 7000 samples were too few for the step (numbers of the longest wave up to 128%).

First version without the three changes above, ranges "49 12 8 6": 18 e rs 1 -0.25821(23), rs 2 -0.271358(62). What each change is worth at 18 e, rs 1 (`pairdiff`, uHa per electron): tail in `repel` -64(4),
range of the contact term -43(4), q^2 up to 81 instead of 49 -68(17).

## Start of a law in 2D
Forces and curvatures from `engine/matrices` with the parts files, 7000 to 12000 samples per cell. Gains in uHa per electron, forecasts from these forces.
- **Same form as in 3D.** The numbers grow like sqrt(rs): those of rs 1 times sqrt 2 gain 287(49) of 324 at rs 2, those of rs 2 divided by sqrt 2 gain 183(40) of 218 at rs 1 (18 e).
- **They carry over between sizes.** `law.py fit`, ridge 100, five cells: law from the other size alone / with the cell's own numbers for the longest wave / all numbers from the cell itself: 18 e rs 1
  -70(44) / -136 / -228, rs 2 -191(47) / -280 / -341, rs 5 -516(102) / -620 / -696, 26 e rs 1 -175(28) / -558 / -494, rs 5 -671(100) / -1215 / -1322. `collective/law_first.txt` is the law from all five; preliminary.
- **Not the 3D numbers.** The law of `../gas-pair-amplitude/collective/law.txt` gains only 23(9) of 340 at 18 e, rs 2.
- **What it says.** U and Y carry 90% of the gain. The pair function grows by the same amount for like and unlike spins, so it is the density channel that theory makes too weak below 1.3 kF. Change of u(q) at
  q = 0.84, 1.18, 1.32, 1.67 kF: rs 1 unlike -0.080 -0.017 -0.007 0.000, like -0.095 -0.031 -0.017 -0.005; rs 2 unlike -0.212 -0.052 -0.024 -0.004, like -0.171 -0.054 -0.027 -0.010. This has the shape S0(q) u(q)^2 (S0: structure factor of the
  free gas, u: unlike spins).
- **One number gives half of it.** `collective/density.py`: u(q) -> u(q) - c S0(q) u(q)^2 for both spin types, backflow in proportion, c = 0.17 at all sizes and densities. Forecast from the forces: 18 e rs 1 -122(29),
  rs 2 -223(40), rs 5 -451(67), 26 e rs 1 -74(74), rs 5 -733(125). The best c of each cell: 0.16(2), 0.17(1), 0.23(2), 0.10(1), 0.21(2). No sqrt(rs) is needed, u^2 brings the growth with density.
  Blind test at 42 e, rs 5, a size that was not used (`pairdiff`, 700 samples): change -0.00050(7),
  from -0.14969(20) to -0.15019(21); best known -0.15071061, target -0.15088016.
  Measured with `pairdiff` in the other cells (uHa per electron): 18 e rs 1 -106(24), rs 2 -274(16), 26 e rs 1 -81(86), rs 5 -673(54). That is as much as the step in 48 numbers at rs 2 and 80% of it at 26 e, rs 5.
  In 3D the same change does nothing at rs 1 and 2 (best c 0.00 to 0.05), c = 0.05 to 0.08 at rs 5 and 0.10 at rs 10, 14 e, where it forecasts -65 of about -119.

### What does not explain the enhancement
- `dynamic=1` (screening of the exchange delayed by the plasmon energy, which is small in 2D): raises unlike spins by 20% at 0.84 kF but by 30 to 66% at 1.2 to 1.9 kF, and lowers like spins. Off by default.
- `doubles.py` (distinguishable-cluster doubles with all ladders): mean amplitudes up to 1.8 kF within 5% of ring sum times repulsion for unlike spins (longest wave -11% at rs 2), 5 to 20% lower for like spins.
  Its correlation energy is 97% (rs 1, 877 plane waves) and 94% (rs 2, 317 plane waves) of the best known one. The rest must come from triples; that their feedback on the pairs is the missing density-channel part is a
  guess, not tested. Use mix=.3 or less (.7 runs away at rs 2). Checked only against 14 e in 3D at rs 1: -0.0373 Ha per electron with 1365 plane waves, exact -0.0380.
- Exchange paths of exp(U) that `excess` leaves out (one-body factor, ladders of particle and hole, hole-hole): second order gives +0.02 to +0.05 at 0.84 kF, the other sign.
- The step from amplitude to state looks right: structure factor at 18 e, rs 2, q = 0.84 kF is 0.325 in the state, 0.32 from mean amplitudes with the exchange part (estimate by hand), 0.306 after the step.
- Sum rule: sum (2 v - v') T over the theory's amplitudes gives 102% (18 e, rs 1), 107% (18 e, rs 2) and 100% (26 e, rs 1) of E - E_HF. At large q the theory's numbers are exponents u, larger than true amplitudes, so the part
  at small q must be too small. This could fix the enhancement without training.

## The spin rule (24 December, evening)
What it is and how it was found: `../gas-pair-amplitude/README.md`, "The spin rule". Like spins take the difference F(q) - F(q') of the amplitude that unlike spins really have, not of the one that the pair terms ask for.

- **Sum rule.** Projected energy minus energy of the state from theory at 18 e: 1637(169), 2832(163) and 3140(191) uHa per electron at rs 1, 2 and 5, that is 1.7, 3.8 and 6.7% of the correlation energy (exact state: 0). In 3D it is 0.8 to 3%.
- **`theory/derive.py ... spin=1.3,1.6`**: the rule for waves from 1.3 to 1.6 kF on. Measured directly on the same samples (`engine/pairdiff`, nothing trained), against the theory without it:

| cell | forecast from forces | measured |
|---|---:|---:|
| 18 e, rs 1 | -96(24) | **-66(14)** |
| 18 e, rs 2 | -135(28) | **-147(15)** |
| 18 e, rs 5 | -164(26) | **-172(15)** |
| 26 e, rs 1 | -110(23) | |
| 26 e, rs 5 | -303(44) | **-226(21)** |

- The place matters here: from 0.9 to 1.2 kF or from 1.7 to 2.1 kF on, the forecast is about half as large, and for all waves it is +73, +20 and -5 at rs 1, 2 and 5. In 3D the rule is best for all waves, together with a cut of the exchange above 2 kF. That cut
  makes 2D worse at rs 1 and 2 and helps only at rs 5.
- Still open in 2D: the pair function of unlike spins is too weak at the longest waves (the part c S0 u^2 above is worth 122, 223 and 451 at rs 1, 2 and 5, forecast).

## Missing
- Precise energies (errors 0.1 to 0.2 mHa so far), the 2D records' level at rs 1 is not reached, 74 e and larger cells not measured, polarized cells not tried.
- The law needs more samples per cell (30000 or more), rs 10, more sizes, and its own nodes for the first two waves.
- Nothing here was checked with the verifier's state code; only the potential energy was compared with its Hamiltonian.
- c = 0.17 was chosen after seeing the best values of 18 e, rs 1 and 2, and 26 e, rs 1 and 5, so only 42 e is a blind test. Where S0 u^2 comes from is not derived.
- Data of these runs (states, forces, small scripts such as `one.py`): shared project folder, `/mnt/project-files/record-book/gas-forces/flat2d.tar.gz`.

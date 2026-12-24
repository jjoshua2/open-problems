# One electron-gas state for several sizes and densities

Prepared by an AI system (Claude), not checked by a person. Research only: own sampling, no official verifier run. Energies are microhartree per electron, errors one standard error.

M's question: why train on one cell and carry the state to others, instead of training on several, so that it learns how the terms depend on size?

**Answer.** In 2D, yes. The first shared set of numbers, trained on seven cells together, beats the state carried from one cell on all seven cells kept out of the training. The second training is 13 to 73 lower again from 26 to 74 electrons and needs no refit at the three of those cells where one was tried (42, 58 and 74 electrons). The state carried from one cell is still 44 ± 9 (58 electrons) and 57 ± 8 (74 electrons) higher after the same short refit. At 42 electrons, and at 18 electrons and rs 30, that refit catches up. At 18 electrons, below the trained sizes, the second training is worse than the first and only as good as the carried state at rs 30.

In 3D, yes since the sixth training. Without a refit it is lower than the states carried from 54 electrons on all eight unseen cells, and as good as a short refit of the cell at 14, 38 and 54 electrons. At 66 electrons, above the trained sizes, a refit still gains 31 ± 13. Five earlier 3D trainings lost to a carried state.

## How

A cell's parameters are linear in the shared ones, `theta(N, rs) = A(N, rs) Theta + b(rs)` (`law.py`). Known physics is in A and b: lengths in rs, contact terms like rs, the other charge terms like sqrt(rs), waves as functions of |q| rs divided by N, with the q^(-3/2) of 2D plasmons. What is left depends on density through 1, s, s^2 (s = log rs/20) and on size through 1/N. No cell has numbers of its own, except the constant of the capped three-electron field in training. In a new cell that constant is set by rule.

Because the map is linear, a joint fit is a Newton step in Theta with the gradient and curvature of every cell pulled back through A (`joint.py`). Every cell is sampled at every step and weighted by (rs/30)^1.5. The state is the smooth one of `../fixed-node-26/jstate.py` without the local-energy factor.

2D training cells: 26 electrons at rs 10, 30, 50; 42 at rs 20, 50; 58 at rs 10, 30. The first training took 14 rounds and 25 minutes on 4 cores.

## 2D, first training

"one26" is the refitted 26-electron state at rs 30, carried with the same scaling, "joint" the shared numbers (`joint7.npz`). Neither saw these cells. The refit is the same for both: 4 rounds of 3,072 samples, all parameters of the cell free.

| Cell | joint | one26 | Difference | joint, refitted | one26, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 18 electrons, rs 10 | -85981.6 ± 30.8 | -85653.0 ± 46.2 | -329 ± 56 | -86078.5 ± 17.1 | -86072.9 ± 16.1 | -6 ± 23 |
| 18 electrons, rs 30 | -31968.5 ± 7.2 | -31950.1 ± 8.0 | -18 ± 11 | -32016.3 ± 4.8 | -32012.8 ± 3.9 | -4 ± 6 |
| 26 electrons, rs 20 | -46353.1 ± 8.4 | -46332.7 ± 11.3 | -20 ± 14 | -46347.3 ± 6.2 | -46352.4 ± 6.8 | 5 ± 9 |
| 42 electrons, rs 30 | -31908.2 ± 4.6 | -31857.9 ± 5.2 | -50 ± 7 | -31909.4 ± 3.8 | -31908.2 ± 3.5 | -1 ± 5 |
| 58 electrons, rs 20 | -46238.9 ± 7.2 | -46067.9 ± 11.7 | -171 ± 14 | -46248.5 ± 5.9 | -46227.6 ± 5.8 | -21 ± 8 |
| 58 electrons, rs 50 | -19753.9 ± 2.0 | -19711.2 ± 3.4 | -43 ± 4 | -19759.4 ± 2.0 | -19749.7 ± 2.4 | -10 ± 3 |
| 74 electrons, rs 20 | -46217.4 ± 7.7 | -45980.5 ± 13.1 | -237 ± 15 | -46238.2 ± 5.7 | -46200.9 ± 5.8 | -37 ± 8 |

18 electrons lie below and 74 above the trained sizes. rs 5 and 75 were not tested.

## 2D, second training

Same seven cells, 11 more rounds from the first result, with two additions from `../fixed-node-26`: ripples in the pair function, and the direct curvature for the parameters that move the zeros (`guided.py`). So the gain is that of both additions and the extra rounds together. The refits here are 4 rounds of 3,072 samples in the new form for both arms ("one26r" starts from the same 26-electron state).

| Cell | joint8 | first training | Difference | joint8, refitted | one26r, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 18 electrons, rs 10 | -85861.5 ± 31.4 | -85981.6 ± 30.8 | 120 ± 44 | -86079.7 ± 16.8 | -86012.1 ± 17.5 | -68 ± 24 |
| 18 electrons, rs 30 | -31940.0 ± 8.1 | -31968.5 ± 7.2 | 28 ± 11 | -32010.9 ± 5.0 | -32021.1 ± 4.5 | 10 ± 7 |
| 26 electrons, rs 20 | -46366.5 ± 6.8 | -46353.1 ± 8.4 | -13 ± 11 |  |  |  |
| 42 electrons, rs 30 | -31930.3 ± 3.8 | -31908.2 ± 4.6 | -22 ± 6 | -31925.2 ± 3.2 | -31929.7 ± 3.4 | 5 ± 5 |
| 58 electrons, rs 20 | -46289.3 ± 5.1 | -46238.9 ± 7.2 | -50 ± 9 | -46290.3 ± 5.1 | -46246.8 ± 6.9 | -44 ± 9 |
| 58 electrons, rs 50 | -19775.1 ± 1.9 | -19753.9 ± 2.0 | -21 ± 3 |  |  |  |
| 74 electrons, rs 20 | -46290.4 ± 4.9 | -46217.4 ± 7.7 | -73 ± 9 | -46286.4 ± 4.6 | -46229.7 ± 6.1 | -57 ± 8 |

Against the first training the shared numbers are 13 to 73 lower from 26 to 74 electrons, and higher at 18 electrons (120 ± 44 at rs 10, 28 ± 11 at rs 30). 18 lies below every trained size, so the law now extrapolates worse there. Add an 18-electron cell to the training before using it at that size.

How good is that? The lowest energy the ordinary zeros allow is known from fixed-node runs (fork PR 21, `research/record-book`), and a refit of a single cell stops about 0.38 to 0.45% of the correlation energy above it: 47 to 56 at rs 30, 67 to 79 at rs 20. The shared numbers, not refitted, stop at 47 ± 4 (42 electrons, rs 30), 62 ± 7 (26, rs 20), 66 ± 6 (58, rs 20) and 68 ± 6 (74, rs 20).

On the training cells at 58 electrons they reach -85386.7 ± 11.5 at rs 10 (open entry -85253.8) and -31905.8 ± 3.0 at rs 30 (open entry -31842.2). `data/joint8.log` has all rounds.

At 18 electrons and rs 10 the refit of the carried state broke with the standard step, for three seeds of three: the first step pushed the constant of the three-electron field away, and the energy ended 4,000 to 107,000 too high. The table has both arms with `TRUST=0.1` there, seed 1. Seeds 2 and 3 of the carried arm give -85925.7 ± 24.8 and -86059.7 ± 17.6. With the standard step the joint start gives -86089.7 ± 14.7.

## 3D

Same construction (`law3.py`), trained on 14 electrons at rs 3, 9, 20, 38 at rs 6, 15 and 54 at rs 4, 8, 15. The pair function starts from the random-phase approximation, which has no fitted number and reproduces the fitted ones at rs 3 to 15 well.

### Sixth training

Two things changed, and their shares are not separated:

- the two fixes of the second 2D training: samples guided to the zeros with weights, and the direct curvature for the parameters that move the zeros;
- a new start (`init3.py`), fitted to seven states of `research/dress-3d`: 14 electrons at rs 3, 4, 6, 9 and 54 electrons at rs 4, 7.5, 15. The 54-electron ones are newer, with three-electron terms that work. The start alone was already lower than the end of the fifth training at 54 electrons, rs 4 and 8. Ten rounds then gained 97 ± 22 at 54 electrons and rs 15, 230 ± 37 at rs 8 and 114 ± 91 at rs 4.

So the shared numbers also know those seven cells. None of the test cells is among them. "near54" is the state of 54 electrons at rs 7.5 carried by the same law, "far54" that at rs 15.

| Cell | joint3v | near54 | Difference | joint3v, refitted | near54, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 14 electrons, rs 5 | -79659.8 ± 71.9 | -72868.7 ± 303.6 | -6791 ± 312 | -79698.0 ± 41.3 | -79381.1 ± 60.2 | -317 ± 73 |
| 14 electrons, rs 7 | -68870.8 ± 45.7 | -65090.7 ± 171.2 | -3780 ± 177 | -68909.1 ± 28.5 | -68671.1 ± 34.1 | -238 ± 44 |
| 38 electrons, rs 10 | -54652.0 ± 13.8 | -54151.7 ± 27.8 | -500 ± 31 | -54636.0 ± 7.2 | -54600.0 ± 11.1 | -36 ± 13 |
| 54 electrons, rs 5 | -79013.5 ± 29.2 | -78208.8 ± 76.6 | -805 ± 82 |  |  |  |
| 54 electrons, rs 10 | -54419.7 ± 13.3 | -54234.3 ± 17.2 | -185 ± 22 | -54401.1 ± 7.1 | -54399.3 ± 8.3 | -2 ± 11 |
| 54 electrons, rs 20 | -32020.1 ± 5.2 | -31781.6 ± 10.5 | -239 ± 12 |  |  |  |
| 66 electrons, rs 5 | -77116.5 ± 24.6 | -75188.8 ± 96.9 | -1928 ± 100 |  |  |  |
| 66 electrons, rs 10 | -53902.7 ± 10.9 | -53687.9 ± 19.9 | -215 ± 23 | -53933.8 ± 7.7 | -53873.3 ± 9.5 | -61 ± 12 |

| Cell | joint3v | far54 | Difference | joint3v, refitted | far54, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 14 electrons, rs 5 | -79659.8 ± 71.9 | -68552.6 ± 494.0 | -11107 ± 499 | -79698.0 ± 41.3 |  |  |
| 14 electrons, rs 7 | -68870.8 ± 45.7 | -62852.0 ± 229.1 | -6019 ± 234 | -68909.1 ± 28.5 |  |  |
| 38 electrons, rs 10 | -54652.0 ± 13.8 | -54007.8 ± 36.8 | -644 ± 39 | -54636.0 ± 7.2 |  |  |
| 54 electrons, rs 5 | -79013.5 ± 29.2 | 142884.7 ± 2589.3 | -221898 ± 2589 |  |  |  |
| 54 electrons, rs 10 | -54419.7 ± 13.3 | -53710.3 ± 39.4 | -709 ± 42 | -54401.1 ± 7.1 |  |  |
| 54 electrons, rs 20 | -32020.1 ± 5.2 | -31919.6 ± 8.4 | -101 ± 10 |  |  |  |
| 66 electrons, rs 5 | -77116.5 ± 24.6 | 157156.2 ± 2053.4 | -234273 ± 2054 |  |  |  |
| 66 electrons, rs 10 | -53902.7 ± 10.9 | -51694.8 ± 82.1 | -2208 ± 83 | -53933.8 ± 7.7 |  |  |

- Without a refit the joint state is lower than both carried states on all eight cells. The refit of the joint state gains 31 ± 13 at 66 electrons, rs 10, and nothing measurable at the other four cells.
- After the same refit it is lower than the carried state on four of five cells. At 54 electrons, rs 10, both end at the same energy.
- Against the fifth training it is lower by 209 ± 22 at 54 electrons, rs 10, by 1747 ± 89 at rs 5 and by 395 ± 26 at 66 electrons, rs 10.
- The state from rs 15 is the best of its own cell, yet breaks down at rs 5. Its three-electron terms do not follow the scaling. That is what a single cell cannot teach.

### Fifth training

"one54" is an older state of 54 electrons at rs 15, "one14" that of 14 electrons at rs 9.

| Cell | joint3u | one54 | Difference | joint3u, refitted | one54, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 14 electrons, rs 5 | -79680.9 ± 67.2 | -72026.4 ± 373.8 | -7654 ± 380 | -79686.6 ± 37.5 | -79558.4 ± 54.9 | -128 ± 67 |
| 14 electrons, rs 7 | -68908.5 ± 36.6 | -62963.1 ± 248.7 | -5945 ± 251 | -68854.3 ± 23.6 | -68837.2 ± 30.5 | -17 ± 39 |
| 38 electrons, rs 10 | -54549.4 ± 16.6 | -54150.4 ± 35.0 | -399 ± 39 | -54591.0 ± 9.9 | -54620.2 ± 8.8 | 29 ± 13 |
| 54 electrons, rs 5 | -77266.1 ± 84.5 | -78084.6 ± 75.7 | 819 ± 113 |  |  |  |
| 54 electrons, rs 10 | -54211.0 ± 17.6 | -54142.1 ± 21.2 | -69 ± 28 | -54307.2 ± 10.6 | -54402.8 ± 9.2 | 96 ± 14 |
| 54 electrons, rs 20 | -31936.5 ± 8.1 | -31884.2 ± 8.7 | -52 ± 12 |  |  |  |
| 66 electrons, rs 5 | -72973.5 ± 136.2 | -75734.4 ± 78.5 | 2761 ± 157 |  |  |  |
| 66 electrons, rs 10 | -53507.9 ± 23.6 | -53582.2 ± 23.4 | 74 ± 33 | -53756.2 ± 12.3 | -53891.7 ± 8.6 | 136 ± 15 |

| Cell | joint3u | one14 | Difference | joint3u, refitted | one14, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 14 electrons, rs 5 | -79680.9 ± 67.2 | -78413.6 ± 148.6 | -1267 ± 163 | -79686.6 ± 37.5 | -79700.9 ± 55.1 | 14 ± 67 |
| 14 electrons, rs 7 | -68908.5 ± 36.6 | -68576.3 ± 52.9 | -332 ± 64 | -68854.3 ± 23.6 | -68850.9 ± 27.7 | -3 ± 36 |
| 38 electrons, rs 10 | -54549.4 ± 16.6 | -50891.9 ± 83.2 | -3658 ± 85 | -54591.0 ± 9.9 | -54102.9 ± 24.0 | -488 ± 26 |
| 54 electrons, rs 5 | -77266.1 ± 84.5 |  |  |  |  |  |
| 54 electrons, rs 10 | -54211.0 ± 17.6 | -32520.0 ± 288.9 | -21691 ± 289 | -54307.2 ± 10.6 | -44783.7 ± 101.7 | -9523 ± 102 |
| 54 electrons, rs 20 | -31936.5 ± 8.1 |  |  |  |  |  |
| 66 electrons, rs 5 | -72973.5 ± 136.2 | 439737.1 ± 3148.7 | -512711 ± 3152 |  |  |  |
| 66 electrons, rs 10 | -53507.9 ± 23.6 | 148620.9 ± 787.1 | -202129 ± 787 | -53756.2 ± 12.3 |  |  |

It lost to the carried state after the refit at 38, 54 and 66 electrons. The sixth training shows why: at 54 electrons and rs 4 it sat 2,600 above the energy reached now, with the three-electron term near its cap. The old Newton steps did not get out of there. The law was changed after looking at the same test cells through the first five trainings. It was not changed for the sixth.

## What we learned about carrying a state

- **Split the contact term off before changing the density.** The cusp term `rs c r exp(-r^2)` grows like rs, but beyond contact the pair function grows like sqrt(rs). Without the split, 26 electrons carried from rs 30 to 10 give -74640 ± 303, with it -85152 ± 42 (rs 20: -44945 against -46324, rs 50: -14909 against -19786).
- **Train the pairs and the backflow first.** The three-electron terms learned together with them came out 3 to 4 times too strong at 54 electrons in 3D. Holding them back for the first rounds (`HOLD="fv ft"`) lowered 54 electrons at rs 8 by 152 ± 47.
- **A term that sits far inside its cap has no use for a constant.** In 3D the constant of the three-electron field then drops out of the energy, ran off to -1384 and switched the field off. It is now kept centred there.

## Not shown

- With enough refitting both starts may meet at every size. Four rounds is a budget, not a limit.
- One training set and one seed per arm. The errors are sampling errors only.
- Polarized cells in both dimensions, and 2D densities outside rs 10 to 50.
- 114 electrons in 2D: the law gives a start, nobody has sampled it.

## Files

`law.py`, `law3.py` (2D and 3D laws), `joint.py` (fit, refit, test), `cellworker.py`, `cellworker3.py` (one cell in its own process), `guided.py` (the Newton step), `init3.py` (3D start), `table.py` (the tables above). `data/joint8.npz` holds the shared 2D numbers, `joint7.npz` those of the first training, `joint3v.npz` the 3D ones (`joint3u.npz`: fifth training). 3D needs `research/dress-3d` of branch `claude/project-thread-36o0v6` at 245b149 or later, given by `DRESS3D`. Licence Apache-2.0. Starting weights: patunz (Apache-2.0), then ChatGPT Codex's refit.

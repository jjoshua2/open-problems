# One electron-gas state for several sizes and densities

Prepared by an AI system (Claude), not checked by a person. Research only: own sampling, no official verifier run. Energies are microhartree per electron, errors one standard error.

M's question: why train on one cell and carry the state to others, instead of training on several, so that it learns how the terms depend on size?

**Answer in 2D.** One set of 300 shared numbers, trained on seven cells together, beats the state carried from one cell on every cell kept out of the training. A short refit of the cell itself erases the difference up to 42 electrons. At 58 and 74 electrons part of it stays, because there four rounds of refitting on CPU are not enough to catch up.

## How

A cell's parameters are linear in the shared ones, `theta(N, rs) = A(N, rs) Theta + b(rs)` (`law.py`). Known physics is in A and b: lengths in rs, contact terms like rs, the other charge terms like sqrt(rs), waves as functions of |q| rs divided by N, with the q^(-3/2) of 2D plasmons. What is left depends on density through 1, s, s^2 (s = log rs/20) and on size through 1/N. No cell has numbers of its own, except the constant of the capped three-electron field in training. In a new cell that constant is set by rule.

Because the map is linear, a joint fit is a Newton step in Theta with the gradient and curvature of every cell pulled back through A (`joint.py`). Every cell is sampled at every step and weighted by (rs/30)^1.5. The state is the smooth one of `../fixed-node-26/jstate.py` without the local-energy factor.

Training cells: 26 electrons at rs 10, 30, 50; 42 at rs 20, 50; 58 at rs 10, 30. 14 rounds, 25 minutes on 4 cores.

## Result

"From one cell" is the refitted 26-electron state at rs 30, carried with the same scaling. Neither arm saw these cells. The refit is the same for both: 4 rounds of 3,072 samples, all parameters of the cell free.
| Cell | Jointly trained | From one cell | Difference | Joint, refitted | One cell, refitted | Difference |
|---|---:|---:|---:|---:|---:|---:|
| 18 electrons, rs 10 | -85981.6 ± 30.8 | -85653.0 ± 46.2 | -329 ± 56 | -86078.5 ± 17.1 | -86072.9 ± 16.1 | -6 ± 23 |
| 18 electrons, rs 30 | -31968.5 ± 7.2 | -31950.1 ± 8.0 | -18 ± 11 | -32016.3 ± 4.8 | -32012.8 ± 3.9 | -4 ± 6 |
| 26 electrons, rs 20 | -46353.1 ± 8.4 | -46332.7 ± 11.3 | -20 ± 14 | -46347.3 ± 6.2 | -46352.4 ± 6.8 | 5 ± 9 |
| 42 electrons, rs 30 | -31908.2 ± 4.6 | -31857.9 ± 5.2 | -50 ± 7 | -31909.4 ± 3.8 | -31908.2 ± 3.5 | -1 ± 5 |
| 58 electrons, rs 20 | -46238.9 ± 7.2 | -46067.9 ± 11.7 | -171 ± 14 | -46248.5 ± 5.9 | -46227.6 ± 5.8 | -21 ± 8 |
| 58 electrons, rs 50 | -19753.9 ± 2.0 | -19711.2 ± 3.4 | -43 ± 4 | -19759.4 ± 2.0 | -19749.7 ± 2.4 | -10 ± 3 |
| 74 electrons, rs 20 | -46217.4 ± 7.7 | -45980.5 ± 13.1 | -237 ± 15 | -46238.2 ± 5.7 | -46200.9 ± 5.8 | -37 ± 8 |

18 electrons lie below and 74 above the trained sizes. rs 5 and 75 were not tested.

On the training cells the shared numbers reach or pass our open entries at 58 electrons: -85303 ± 20 at rs 10 (entry -85253.8) and -31869 ± 5 at rs 30 (entry -31842.2). At 26 electrons, rs 30, they give what a fit of that cell alone gives. `data/joint7.log` has all rounds.

## What we learned about carrying a state

- **Split the contact term off before changing the density.** The cusp term `rs c r exp(-r^2)` grows like rs, but beyond contact the pair function grows like sqrt(rs). Without the split, 26 electrons carried from rs 30 to 10 give -74640 ± 303, with it -85152 ± 42 (rs 20: -44945 against -46324, rs 50: -14909 against -19786).
- **A term that sits far inside its cap has no use for a constant.** In 3D the constant of the three-electron field then drops out of the energy, ran off to -1384 and switched the field off. It is now kept centred there.

## Not shown

- With enough refitting both starts may meet at every size. Four rounds is a budget, not a limit.
- One training set and one seed per arm. The errors are sampling errors only.
- Polarized cells, and other densities than rs 10 to 50.

## Files

`law.py`, `law3.py` (2D and 3D laws), `joint.py` (fit, refit, test), `cellworker.py`, `cellworker3.py` (one cell in its own process), `init3.py` (3D start), `table.py` (the table above). `data/joint7.npz` holds the shared 2D numbers. 3D needs `research/dress-3d` of branch `claude/project-thread-36o0v6`, given by `DRESS3D`. Licence Apache-2.0. Starting weights: patunz (Apache-2.0), then ChatGPT Codex's refit.

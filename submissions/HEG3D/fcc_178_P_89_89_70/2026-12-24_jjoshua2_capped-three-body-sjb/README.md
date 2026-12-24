# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_178_P_89_89_70

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.01064553 ± 0.00000012 hartree per electron, 178 electrons (unpolarized), rs 70, primitive fcc cell, Gamma point.
The value to beat is -0.0105749(3), VMC (SJ) of Azadi and Drummond (2022), so this is 70.6 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. 83 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 500 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **The sampling ran in our own C++ kernels, and the unmodified verifier was not run**, because its JAX path is too slow on our CPU at this size. The kernels make the same Metropolis moves and compute the local energy. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256.

The seeds were drawn at random before each run, and these are the only two runs of this state.

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
| seed 1229519287 | all electrons | 65,536 | -0.01064544 ± 0.00000018 | qualified | rhat, modes |
| seed 1924878467 | one electron | 65,536 | -0.01064559 ± 0.00000016 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.6 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 1e-12).
- On two random and two equilibrated configurations of this state, our log|psi| agrees with the verifier's to a relative 4.5e-15, and our local energy agrees with its forward Laplacian to 2.8e-05 microhartree per electron.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.01064540 ± 0.00000037.
- Separate fresh samples with gradient-guided moves: -0.01064547 ± 0.00000020 (20,480 samples).
- The two kinetic energies differ by 2.8 ± 1.8 and 0.9 ± 1.6 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are 0.7 ± 1.7 and -1.9 ± 1.5. The energy uses the other form.
- Largest split R-hat: 1.0177 and 1.0147 (the verifier warns above 1.01). This is the larger of the values for the energy and for log|psi|. For the energy alone it is 1.0059 and 1.0051.
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

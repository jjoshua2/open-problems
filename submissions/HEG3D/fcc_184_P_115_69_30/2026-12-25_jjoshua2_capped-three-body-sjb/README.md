# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_184_P_115_69_30

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.02262345 ± 0.00000025 hartree per electron, 184 electrons (115 up, 69 down), rs 30, primitive fcc cell, Gamma point.
The value to beat is -0.0224577(6), VMC (SJ) of Azadi and Drummond (2022), so this is 165.8 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. 83 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 500 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **Its inner loops ran in our C++ code**: the same Metropolis moves, and the local energy, because the JAX path is too slow on our CPU. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256.

The seeds were fixed beforehand, and these are the only two complete runs of this state.

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
| seed 1 | all electrons | 65,536 | -0.02262330 ± 0.00000035 | qualified | rhat, tails, modes |
| seed 2 | one electron | 65,536 | -0.02262361 ± 0.00000035 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.6 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 9e-13).
- Our local energy agrees with the verifier's to 0.02 microhartree per electron on test configurations of this code, by the forward Laplacian, the Hessian and finite differences.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.02262300 ± 0.00000095.
- Separate fresh samples with gradient-guided moves: -0.02262262 ± 0.00000055 (20,480 samples).
- The two kinetic energies differ by -57.0 ± 32.7 and 17.7 ± 9.6 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are -10.2 ± 7.0 and 12.8 ± 6.5. The energy uses the other form.
- Largest split R-hat: 1.0142 and 1.0116 (the verifier warns above 1.01).
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

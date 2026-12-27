# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_216_P_189_27_30

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.02255261 ± 0.00000021 hartree per electron, 216 electrons (189 up, 27 down), rs 30, primitive fcc cell, Gamma point.
The value to beat is -0.0224319(5), VMC (SJ) of Azadi and Drummond (2022), so this is 120.7 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. 83 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 400 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **Its inner loops ran in our C++ code**: the same Metropolis moves, and the local energy, because the JAX path is too slow on our CPU. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256.

The seeds were fixed beforehand, and these are the only two complete runs of this state.

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
| seed 1 | all electrons | 65,536 | -0.02255281 ± 0.00000030 | qualified | rhat, modes |
| seed 2 | one electron | 65,536 | -0.02255239 ± 0.00000030 | qualified | rhat, tails, modes |

Combined by inverse variance. The runs differ by 1.0 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 1e-12).
- Our local energy agrees with the verifier's to 0.02 microhartree per electron on test configurations of this code, by the forward Laplacian, the Hessian and finite differences.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.02255159 ± 0.00000067.
- Separate fresh samples with gradient-guided moves: -0.02255258 ± 0.00000055 (15,360 samples).
- The two kinetic energies differ by 2.1 ± 10.7 and 6.7 ± 11.0 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are -3.6 ± 7.2 and -1.3 ± 7.6. The energy uses the other form.
- Largest split R-hat: 1.0113 and 1.0137 (the verifier warns above 1.01).
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

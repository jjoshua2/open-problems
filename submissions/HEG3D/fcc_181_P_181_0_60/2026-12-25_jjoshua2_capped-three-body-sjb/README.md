# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_181_P_181_0_60

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.01224833 ± 0.00000011 hartree per electron, 181 electrons (fully polarized), rs 60, primitive fcc cell, Gamma point.
The value to beat is -0.0122180(3), VMC (SJB) of Azadi and Drummond (2022), so this is 30.3 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. Terms between opposite spins and the spin density waves drop out here. 33 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 500 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **The sampling ran in our own C++ kernels, and the unmodified verifier was not run**, because its JAX path is too slow on our CPU at this size. The kernels make the same Metropolis moves and compute the local energy. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256.

The seeds were drawn at random before each run, and these are the only two runs of this state.

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
| seed 1178778415 | all electrons | 65,536 | -0.01224826 ± 0.00000015 | qualified | rhat, modes |
| seed 119456064 | one electron | 65,536 | -0.01224842 ± 0.00000015 | qualified | rhat, modes, kinetic_estimators |

Combined by inverse variance. The runs differ by 0.8 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 2e-12).
- On two random and two equilibrated configurations of this state, our log|psi| agrees with the verifier's to a relative 1.1e-15, and our local energy agrees with its reverse-mode Hessian trace to 3.3e-05 microhartree per electron.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.01224843 ± 0.00000034.
- Separate fresh samples with gradient-guided moves: -0.01224811 ± 0.00000018 (20,480 samples).
- The two kinetic energies differ by -0.5 ± 4.0 and 8.1 ± 2.7 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are 1.1 ± 2.1 and 1.8 ± 2.5. The energy uses the other form.
- One run's kinetic check warned, so 102,400 more samples were drawn with gradient-guided moves. There the two kinetic energies differ by 4.6 ± 1.9, or 2.0 ± 1.3 with the tail summed, and the energy is -0.01224818 ± 0.00000009.
- Largest split R-hat: 1.0123 and 1.0174 (the verifier warns above 1.01). This is the larger of the values for the energy and for log|psi|. For the energy alone it is 1.0034 and 1.0046.
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

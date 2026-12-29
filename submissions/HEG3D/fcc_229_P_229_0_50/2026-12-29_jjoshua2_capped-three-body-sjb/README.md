# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_229_P_229_0_50

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.01440440 ± 0.00000011 hartree per electron, 229 electrons (fully polarized), rs 50, primitive fcc cell, Gamma point.
The value to beat is -0.0143463(4), VMC (SJ) of Azadi and Drummond (2022), so this is 58.1 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. Terms between opposite spins drop out here. 33 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 400 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

Two **accelerated** runs on our own machine, one with each of the verifier's two samplers. They use the verifier's `evaluate()` (v1.14.3) with its warm-up length, statistics and gates. Its inner loops, the Metropolis moves and the local energy (Ewald sum and forward Laplacian), ran in our C++ code in both runs, because the JAX path is too slow on our CPU. The code is [`sjb.cpp`](https://github.com/jjoshua2/open-problems/blob/034411e89a73d0ed528ffcc14993ece79ec0237e/research/heg3d-fcc/claude-q15/sjb.cpp), called by [`vscore.py`](https://github.com/jjoshua2/open-problems/blob/034411e89a73d0ed528ffcc14993ece79ec0237e/research/heg3d-fcc/claude-q15/vscore.py). The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256. **QMBL has not measured this state, and the unmodified `op_verify.py score` was not run.**

The seeds were fixed beforehand, and these are the only two complete runs of this state. They share the energy code, so they check the sampling and not the energy code. The comparison with the packaged state below does that.

| run | sampler | warm-up moves | samples | energy per electron | status | warnings |
|---|---|---:|---:|---|---|---|
| seed 1 | first, all electrons move | 4,580 | 65,536 | -0.01440447 ± 0.00000015 | qualified | rhat, modes |
| seed 2 | second, one electron moves | 1,048,820 | 65,536 | -0.01440432 ± 0.00000016 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.7 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 3e-12).
- Our C++ code against the packaged JAX state, by `compare-evaluators` of our fork's research verifier (research-stable 2.7.1): on 20 configurations, 8 samples of each run and 4 with a dense clump, log|psi| agrees to 6e-12 and the kinetic energy to 9e-13 hartree. The C++ code computes no sign, which neither the moves nor the energy need.
- In each run, log|psi| of 1,024 samples was asked again from the packaged state: largest relative difference 2e-15.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.01440427 ± 0.00000034.
- Separate fresh samples with gradient-guided moves: -0.01440430 ± 0.00000026 (15,360 samples).
- The two kinetic energies differ by -0.6 ± 5.1 and 8.4 ± 3.5 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are -1.7 ± 3.2 and 2.2 ± 3.0. The energy uses the other form.
- Largest split R-hat: 1.0108 and 1.0148 (the verifier warns above 1.01).

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

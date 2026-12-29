# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_184_P_161_23_80

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.00942485 ± 0.00000009 hartree per electron, 184 electrons (161 up, 23 down), rs 80, primitive fcc cell, Gamma point.
The value to beat is -0.0093734(3), VMC (SJ) of Azadi and Drummond (2022), so this is 51.4 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. 83 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 500 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

Two **accelerated** runs on our own machine, one with each of the verifier's two samplers. They use the verifier's `evaluate()` (v1.14.3) with its warm-up length, statistics and gates. Its inner loops, the Metropolis moves and the local energy (Ewald sum and forward Laplacian), ran in our C++ code in both runs, because the JAX path is too slow on our CPU. The code is [`sjb.cpp`](https://github.com/jjoshua2/open-problems/blob/034411e89a73d0ed528ffcc14993ece79ec0237e/research/heg3d-fcc/claude-q15/sjb.cpp), called by [`vscore.py`](https://github.com/jjoshua2/open-problems/blob/034411e89a73d0ed528ffcc14993ece79ec0237e/research/heg3d-fcc/claude-q15/vscore.py). The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256. **QMBL has not measured this state, and the unmodified `op_verify.py score` was not run.**

The seeds were fixed beforehand, and these are the only two complete runs of this state. They share the energy code, so they check the sampling and not the energy code. The comparison with the packaged state below does that.

| run | sampler | warm-up moves | samples | energy per electron | status | warnings |
|---|---|---:|---:|---|---|---|
| seed 1 | first, all electrons move | 3,680 | 65,536 | -0.00942491 ± 0.00000012 | qualified | rhat, modes |
| seed 2 | second, one electron moves | 677,120 | 65,536 | -0.00942476 ± 0.00000014 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.9 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 1e-12).
- Our C++ code against the packaged JAX state, by `compare-evaluators` of our fork's research verifier (research-stable 2.7.1): on 20 configurations, 8 samples of each run and 4 with a dense clump, log|psi| agrees to 5e-12 and the kinetic energy to 5e-13 hartree. The C++ code computes no sign, which neither the moves nor the energy need.
- In each run, log|psi| of 1,024 samples was asked again from the packaged state: largest relative difference 5e-15.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.00942470 ± 0.00000024.
- Separate fresh samples with gradient-guided moves: -0.00942478 ± 0.00000015 (20,480 samples).
- The two kinetic energies differ by -1.8 ± 1.5 and 1.1 ± 1.8 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are -2.7 ± 1.4 and 1.0 ± 1.3. The energy uses the other form.
- Largest split R-hat: 1.0180 and 1.0147 (the verifier warns above 1.01).

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

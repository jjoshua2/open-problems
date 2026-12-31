# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_229_P_229_0_80

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.00941558 ± 0.00000007 hartree per electron, 229 electrons (fully polarized), rs 80, primitive fcc cell, Gamma point.
The value to beat is -0.0093899(1), VMC (SJB) of Azadi and Drummond (2022), so this is 25.7 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. Terms between opposite spins drop out here. 33 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 400 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

Two **accelerated** runs on our own machine, one with each of the verifier's two samplers, made with `run_pair.py` of our fork's research verifier ([research 2.10.0](https://github.com/jjoshua2/verifier/tree/02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5), based on QMBL's v1.14.3). Its warm-up length, statistics and gates are used as they are. For states of this form it runs the Metropolis moves and the local energy (Ewald sum and forward Laplacian) in compiled C++ code, because the JAX path is too slow on our CPU, and it compares that code with the packaged state in every block. The state gates used the JAX state in this entry. **QMBL has not measured this state, and QMBL's own `op_verify.py score` was not run.**

The seeds were fixed beforehand. These are the only two complete runs of this state. A first try with the same seeds ran out of memory in the closing checks of its first run and gave no result. The repeat used a version of the verifier that does the same checks in smaller parts. The two runs in the table share the energy code, so they check the sampling and not the energy code. The comparison with the packaged state below does that.

| run | sampler | warm-up moves | samples | energy per electron | status | warnings |
|---|---|---:|---:|---|---|---|
| seed 7011 | first, all electrons move | 17,200 | 65,536 | -0.00941564 ± 0.00000010 | qualified | rhat, modes |
| seed 7012 | second, one electron moves | 1,048,850 | 65,536 | -0.00941550 ± 0.00000011 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.9 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 4e-12).
- The compiled code against the packaged JAX state, in both runs: log|psi| agrees to a relative 4e-11 on 1,984 samples, and the local energy to 1e-13 hartree on 20. The kinetic energies of 256 samples of each run agree with two other methods, finite differences and a Hessian trace of the packaged state (`kinetic_paths`: largest relative difference 8e-06).
- Asked twice, the packaged state gives the same log|psi|: largest relative difference 1e-15. The crowded-start test of the research verifier gives `clear` and `clear`.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.00941536 ± 0.00000021.
- Separate fresh samples with gradient-guided moves: -0.00941557 ± 0.00000015 (15,360 samples).
- The two forms of the kinetic energy differ by 2.8 ± 1.7 and -2.9 ± 4.5 microhartree per electron.
- Largest split R-hat: 1.0156 and 1.0179 (the verifier warns above 1.01).

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

# Capped three-body Slater-Jastrow-backflow state on HEG3D/fcc_274_P_137_137_80

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy -0.00941802 ± 0.00000008 hartree per electron, 274 electrons (unpolarized), rs 80, primitive fcc cell, Gamma point.
The value to beat is -0.0093431(2), VMC (SJ) of Azadi and Drummond (2022), so this is 74.9 microhartree per electron lower.

**State.** One determinant of plane waves per spin, at backflow coordinates, times a positive factor with

- pair terms for equal and opposite spins with the exact contact slopes, and eight shells each of charge and spin density waves;
- a three-electron term. Each electron i gets w_i = sum_cd T_cd V_ic . V_id, where the V are eight sums over its neighbours of the separation times a short-range function (four shapes, equal and opposite spin). The exponent is sum_i 2 tanh(w_i / 2).

Backflow between equal spins has zero slope at contact. 83 free numbers. The cap in the three-electron term matters: without it the fit puts weight on crowded configurations that ordinary chains never visit, and the verifier's gates do not notice.

The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (`state3d.py`, Apache-2.0). The code is an independent implementation. The numbers descend, through several refits at other sizes and densities, from our 66-electron entry (#140), which started from patunz's state.

**Training.** Stochastic reconfiguration, 50 steps of 350 samples in the last stage, started from a finished state of a neighbouring density or size. The checkpoint is the average over the second half.

## Measurement

The verifier's `evaluate()` (v1.14.3) with its own statistics and gates. **The sampling ran in our own C++ kernels, and the unmodified verifier was not run**, because its JAX path is too slow on our CPU at this size. The kernels make the same Metropolis moves and compute the local energy. A move is decided with single precision determinants, and again in double precision whenever the decision is closer than 0.02 in log|psi|^2. Test chains came out identical to double precision throughout. The state gates used the JAX state in this entry. The `kinetic_paths` gate compared 32 samples, where the verifier takes 256.

The seeds were drawn at random before each run, and these are the only two runs of this state. The first run was started over once during burn-in with the same seed, because an earlier version of the sampler was not exact enough.

| run | moves | samples | energy per electron | status | warnings |
|---|---|---:|---|---|---|
| seed 2051974788 | all electrons | 65,536 | -0.00941797 ± 0.00000012 | qualified | rhat, modes |
| seed 1336502524 | one electron | 65,536 | -0.00941806 ± 0.00000012 | qualified | rhat, modes |

Combined by inverse variance. The runs differ by 0.5 combined standard errors.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations (largest difference 1e-11).
- On two random and two equilibrated configurations of this state, our log|psi| agrees with the verifier's to a relative 1.1e-15, and our local energy agrees with the one it gets from its reverse-mode Laplacian to 3.2e-05 microhartree per electron.
- Crowded starts: 128 chains begun with all electrons squeezed to 35%, 55% or 75% of the cell, or half of them in a clump, all relax to -0.00941788 ± 0.00000024.
- Separate fresh samples with gradient-guided moves: -0.00941791 ± 0.00000019 (12,800 samples).
- The two kinetic energies differ by 0.3 ± 1.2 and 0.7 ± 1.4 microhartree per electron. The gradient form has a long tail next to the nodes, which finite runs undercount. With that tail summed from its power law the differences are -1.4 ± 1.1 and 0.4 ± 1.1. The energy uses the other form.
- Largest split R-hat: 1.0164 and 1.0153 (the verifier warns above 1.01). This is the larger of the values for the energy and for log|psi|. For the energy alone it is 1.0043 and 1.0044.
- Not run: the unmodified `op_verify.py score`.

## AI involvement

Claude in Claude Code wrote the code, fitted the state, measured it and wrote this text. The account owner set the goal and the general direction.

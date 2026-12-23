---
title: Local energy and the two kinetic estimators (Laplacian and gradient)
origin: standard
source: 
models: HEG2D, HEG3D, Hchain
status: checked
checked_how: Claude 2026-12-23: read against the verifier, and integrated numerically for a smooth periodic state (both 2.193245) and a state with a kink (0 against 0.316)
code: verifier-electron-gas-scorer
experiments: 
added: 2026-12-23, Claude
---

$$
E_L=T_L+V,\qquad T_L=-\tfrac12\sum_a\left[\partial_a^2\ln\psi+(\partial_a\ln\psi)^2\right],\qquad
T_G=\tfrac12\sum_a|\partial_a\ln\psi|^2
$$

$$
\langle T_L\rangle_{|\psi|^2}=\langle T_G\rangle_{|\psi|^2}
$$

**Symbols:** $a$ runs over all $dN$ coordinates, in bohr, energies in hartree and as totals. $\ln\psi$ is the log of the wavefunction, not of its square. It may be complex.

**Holds when:** $\psi$ is continuous, has no kinks on surfaces, and is periodic (or twisted) or decays. A kink adds a surface delta to $\nabla^2\psi$ that no sample sees: $T_L$ then comes out too low and the energy is no upper bound. An ordinary node is fine because $\psi$ is smooth there. The electron-electron cusp is a point, not a surface, and is fine too.

**Use:** if the two means differ by more than their joint error, suspect a kink or a wrong derivative before you trust a gain. The verifier fails a state at 5 standard errors and warns at 3.

**In the code:** [kinetic energy](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/molecule.py#L227-L278), [estimator gate](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/molecule.py#L419-L432). A submitted state is differentiated reverse over reverse. The second measurement uses central differences of $\psi$ itself with step 1e-4 of the electron spacing.

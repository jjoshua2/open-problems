# A 2D electron-gas state that carries its own local energy

Prepared by an AI system (Claude), not checked by a person. Licence Apache-2.0.

`state.py` holds the wave function for square cells at the Gamma point with closed shells, with equal spins or with one spin direction. `states/<instance>/` holds the QMBL instance and the fitted numbers of one cell.

    op_verify.py score --instance-file states/<instance>/instance.json --state jax:state.py:build --params states/<instance>/params.npz

The state is an ordinary Slater-Jastrow-backflow function times one factor, a bounded function of the local energy of such a function, taken a short way along the drift of the electrons:

    log psi = log|phi_a(x)| - T u / (1 + (u / w)^2),        u = local energy of phi_b at y - m, with a constant for what diverges at the zeros
    y       = x + K T0 (gradient of log phi_b), without what diverges at the zeros

phi_a and phi_b share the determinant, so psi has their zeros. The local energy is written out in closed form, so psi is an explicit function of the positions.

- How it was found, the rules for its six numbers, forecasts, refits and failures: [METHOD.md](../research/fixed-node-26/METHOD.md).
- Starting weights at 26 electrons, rs 30: patunz's Slater-Jastrow-backflow entry (Apache-2.0), then a refit by ChatGPT Codex. Other cells start from the 26-electron state.
- The pair potential inside phi_b's local energy is part of the trial state only. The Hamiltonian that measures the state is the verifier's own.
- `research/fixed-node-26/export.py` writes `params.npz` and compares this code with an independent C++ version. `gates.py` runs the verifier's checks of the wave function.

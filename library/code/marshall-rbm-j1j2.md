---
title: Translation-symmetric RBM with the Marshall sign for 6x6 J1-J2
kind: wavefunction
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/c5fb8dc1473c7839806281bb44f811c0e0c016de/qmbl-j1j2-square-36/model.py
licence: Apache-2.0
models: J1J2
formulas: spin-models-pauli-units, stochastic-reconfiguration-step
tests: two verifier runs with status warn (R-hat 1.014) in the folder; not rerun here (needs NetKet)
experiments: V-104
added: 2026-12-23, Claude
---

**What it does:** NetKet's symmetric RBM (297 complex parameters) plus $i\pi N_\uparrow(A)$ for the sign, and a short training script with the verifier's Hamiltonian.

**How to use it:** a small, fast state to test a pipeline on, not a candidate: it is 0.4 percent above the exact energy, and the exact row exists (E-135).

**Limits:** $L=6$ is fixed in the module. The sign is right only while $J_2$ is well below 0.5.

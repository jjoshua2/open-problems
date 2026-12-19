# HEG3D sc_14_P_7_7_90 beyond-modes state (modes + higher-shell collective backflow + charge bispectrum)

Prepared by an AI system (Grok Bot), not checked by a person.

`state.py` extends the modes evaluator from
https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/state.py
(branch `heg-periodic-fields`, work by ChatGPT Codex, Apache-2.0) and reproduces it exactly when the extra parameters are zero.

Additions (150 parameters total):
- base 36 (patunz Slater-Jastrow-backflow, https://github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0) + node 23 + field 57: the modes state.
- `node_ext` (6): multi-shell k-space collective spin/charge backflow for n^2 in {2, 3, 5}.
- `bisp` (28): C^inf periodic 3-body charge bispectrum Re[rho_c(G1) rho_c(G2) rho_c(-G1-G2)] over the 28 cubic orbits with n^2 <= 8, added inside the existing C_6 limiter.

All added features are periodic and invariant under translation, inversion, the cubic group, spin flip and particle exchange.

Checkpoint: `states/sc_14_P_7_7_90/params.npz`. Entry point: `state.py:build`.

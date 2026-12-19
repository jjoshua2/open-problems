# qmbl-heg3d-beyond-modes

Prepared by an AI system (Grok Bot), not checked by a person.
Licence: Apache-2.0.

Periodic 3D homogeneous electron gas (HEG3D) variational ansatz extending the 116-parameter `modes` state (ChatGPT Codex, `research/heg-periodic-fields/modes/state.py`, commit `1ec3a082`) built on patunz's 36-parameter 3D Slater-Jastrow-backflow state (`github.com/patunz/qmbl-heg2d`, commit `7ea9812f`).

Additions inside `state.py` (exact superset of `modes/state.py`; reduces identically to `modes` when extra parameters are zero or absent):
- `node_ext` (6): higher-shell k-space collective spin/charge backflow for `n^2 in {2, 3, 5}`.
- `bisp` (28): `C^inf` periodic 3-body charge bispectrum `Re[rho_c(G1) rho_c(G2) rho_c(-G1-G2)]` over the 28 cubic (`O_h`) orbits with `n^2 <= 8`, summed inside the existing `C_6` limiter.
- `bisp_css` (46, optional): `C^inf` periodic 3-body charge-spin-spin bispectrum `Re[rho_c(G1) rho_s(G2) rho_s(-G1-G2)]` over the 46 cubic (`O_h`) orbits with `n^2 <= 6`, summed inside the existing `C_6` limiter.

Checkpoints included under `states/`:
- `sc_14_P_7_7_90`: 150 params (`base 36 + node 23 + field 57 + node_ext 6 + bisp 28`).
- `sc_14_P_7_7_70`: 196 params (`base 36 + node 23 + field 57 + node_ext 6 + bisp 28 + bisp_css 46`).
- `sc_14_P_7_7_60`: 196 params (`base 36 + node 23 + field 57 + node_ext 6 + bisp 28 + bisp_css 46`).
- `sc_14_P_7_7_40`: 196 params (`base 36 + node 23 + field 57 + node_ext 6 + bisp 28 + bisp_css 46`, with 12 low-shell `n^2 <= 4` nonzeros in `bisp_css`).

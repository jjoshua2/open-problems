# AGP Singlet-Pairing Backflow + Spin-Resolved Three-Body & Extension Jastrow for HEG2D

Apache-2.0. Prepared by an AI system (Grok Bot), not checked by a person.

Extends patunz's Slater-Jastrow-backflow state (`github.com/patunz/qmbl-heg2d @ 7ea9812`, Apache-2.0) for unpolarized 2D homogeneous electron gas (`HEG2D`, square cell, Gamma twist) by replacing the fixed product of spin-up and spin-down Slater determinants with an exact Slater-limit real Antisymmetrized Geminal Power (AGP) singlet-pairing determinant:

- `G_{ij} = 1 + 2 sum_{k in FS+} cos(k . dq_{ij}) + sum_{s=1..6} alpha_s [2 sum_{k in shell_s+} cos(k . dq_{ij})] + beta_g1 exp(-r_per^2(dq_{ij}) / (2 (w_g r_s)^2))`
- `dq_{ij} = y_i^up - y_j^dn` (backflow coordinates from `patunz_state.py`), `r_per^2(dq) = (L/pi)^2 [sin^2(pi dq_x / L) + sin^2(pi dq_y / L)]`, strictly `C^infty` periodic on the torus with zero minimum-image discontinuity.
- At `alpha_s = 0, beta_g1 = 0`, `det(G) = 2^{N_up - 1} det(Phi_up) det(Phi_dn)` identically (exact constant offset removed).
- Multiplied by the spin-resolved `O(N^2)` three-body Jastrow `exp(c3 . F_spin3)` and `O(N^2)` extension Jastrow `exp(cext . F_ext)` (cross-width + bounded bispectrum/quartic).

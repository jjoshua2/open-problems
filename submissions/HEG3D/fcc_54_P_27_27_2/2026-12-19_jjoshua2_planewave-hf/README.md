# Plane-wave HF first state — HEG3D/fcc_54_P_27_27_2

Parametric plane-wave Hartree-Fock Slater determinant for the 54-electron fcc HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First verified state on
this no-bar row.

- combined energy/electron: 0.040913367271855745 Ha
- verified: True, claim_ready: True, first_state_candidate: True
- two independent 65536-sample verifier measurements, both status pass
- honest caveat: uncorrelated mean-field; correlation at rs 2 is worth order 0.01-0.05 Ha/e, so this
  foothold is expected to fall to any correlated method. Submitted to open the row.

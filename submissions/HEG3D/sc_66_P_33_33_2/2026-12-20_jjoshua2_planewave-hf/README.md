# Plane-wave HF first state — HEG3D/sc_66_P_33_33_2

Parametric plane-wave Hartree-Fock Slater determinant for the 66-electron simple-cubic HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First verified state on
this no-bar row.

- combined energy/electron: 0.03422231670986909 Ha
- verified: True, claim_ready: True, first_state_candidate: True
- two independent 65536-sample verifier measurements (seeds 201/202), combined
- honest caveat: uncorrelated mean-field; correlation at rs 2 is worth order 0.01-0.05 Ha/e, so this
  foothold is expected to fall to any correlated method. Submitted to open the row.
- seed202 carried a Hill tail-index warn (heavy local-energy tails, typical of uncorrelated
  determinants); all correctness gates pass.

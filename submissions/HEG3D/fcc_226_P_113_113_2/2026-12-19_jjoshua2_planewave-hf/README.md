# Plane-wave HF first state — HEG3D/fcc_226_P_113_113_2

Parametric plane-wave Hartree-Fock Slater determinant for the 226-electron fcc HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First state on
this no-variational-bar row (only row: FN-DMC projected row 0.00202 Ha/e).

- analytic HF energy/electron: 0.041732245183327535 Ha (kinetic 0.2761072616316764 + exchange -0.16083665693348725 + Madelung/background xi -0.1470767190297233; closed shell)
- entrant energy is the exact Hartree-Fock expectation of this determinant, computed
  deterministically (verifier hf_energy identity), hence sigma_method deterministic with no
  samples; maintainer sampling should reproduce it within a few sigma
  (expected sigma ~1.04e-04 Ha/e at the standard budget, scaled from the fcc_54 entry)
- checks: checkpoint k-sets equal the verifier Fermi sea exactly; logpsi parity vs the
  verifier Slater model max rel. deviation 1.326e-12 on random configs;
  compression squeeze B maxima {'0.14': -4899.650572193466, '0.5': -1277.8421303245811, '0.85': -171.64117730931224} (all strongly negative)
- honest caveat: uncorrelated mean-field; correlation is worth order 0.01-0.05 Ha/e at rs 2,
  so this foothold is expected to fall to any correlated method. Submitted to open the row.

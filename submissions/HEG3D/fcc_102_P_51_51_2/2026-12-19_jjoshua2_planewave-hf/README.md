# Plane-wave HF first state — HEG3D/fcc_102_P_51_51_2

Parametric plane-wave Hartree-Fock Slater determinant for the 102-electron fcc HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First state on
this no-variational-bar row (only row: FN-DMC projected row 0.00081 Ha/e).

- analytic HF energy/electron: 0.03870782348712961 Ha (kinetic 0.2761810576628113 + exchange -0.14160309454292605 + Madelung/background xi -0.1917402792655113; closed shell)
- entrant energy is the exact Hartree-Fock expectation of this determinant, computed
  deterministically (verifier hf_energy identity), hence sigma_method deterministic with no
  samples; maintainer sampling should reproduce it within a few sigma
  (expected sigma ~1.54e-04 Ha/e at the standard budget, scaled from the fcc_54 entry)
- checks: checkpoint k-sets equal the verifier Fermi sea exactly; logpsi parity vs the
  verifier Slater model max rel. deviation 0.000e+00 on random configs;
  compression squeeze B maxima {'0.14': -1724.781055376724, '0.5': -455.9760371799587, '0.85': -60.9104003763314} (all strongly negative)
- honest caveat: uncorrelated mean-field; correlation is worth order 0.01-0.05 Ha/e at rs 2,
  so this foothold is expected to fall to any correlated method. Submitted to open the row.

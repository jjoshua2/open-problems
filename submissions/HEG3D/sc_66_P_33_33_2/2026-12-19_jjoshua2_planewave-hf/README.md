# Plane-wave HF first state — HEG3D/sc_66_P_33_33_2

Parametric plane-wave Hartree-Fock Slater determinant for the 66-electron sc HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First state on
this no-variational-bar row (only row: FN-DMC projected row -0.00208 Ha/e).

- analytic HF energy/electron: 0.03396113222386005 Ha (kinetic 0.27484977301587077 + exchange -0.13200381365716732 + Madelung/background xi -0.21776965426968684; closed shell)
- entrant energy is the exact Hartree-Fock expectation of this determinant, computed
  deterministically (verifier hf_energy identity), hence sigma_method deterministic with no
  samples; maintainer sampling should reproduce it within a few sigma
  (expected sigma ~1.92e-04 Ha/e at the standard budget, scaled from the fcc_54 entry)
- checks: checkpoint k-sets equal the verifier Fermi sea exactly; logpsi parity vs the
  verifier Slater model max rel. deviation 0.000e+00 on random configs;
  compression squeeze B maxima {'0.14': -996.8075721816767, '0.5': -263.10993797489385, '0.85': -32.78797266209651} (all strongly negative)
- honest caveat: uncorrelated mean-field; correlation is worth order 0.01-0.05 Ha/e at rs 2,
  so this foothold is expected to fall to any correlated method. Submitted to open the row.

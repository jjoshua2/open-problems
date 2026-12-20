# Plane-wave HF first state — HEG3D/sc_114_P_57_57_0.5

Parametric plane-wave Hartree-Fock Slater determinant for the 114-electron sc HEG cell at rs 0.5.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First state on
this no-variational-bar row (only row: ph-AFQMC projected row 3.48453 Ha/e).

- analytic HF energy/electron: 3.549203928723629 Ha (kinetic 4.489359936352043 + exchange -0.577155650723438 + Madelung/background xi -0.7260007138099528; closed shell)
- entrant energy is the exact Hartree-Fock expectation of this determinant, computed
  deterministically (verifier hf_energy identity), hence sigma_method deterministic with no
  samples; maintainer sampling should reproduce it within a few sigma
  (expected sigma ~5.84e-04 Ha/e at the standard budget, scaled from the fcc_54 entry)
- checks: checkpoint k-sets equal the verifier Fermi sea exactly; logpsi parity vs the
  verifier Slater model max rel. deviation 0.000e+00 on random configs;
  compression squeeze B maxima {'0.14': -2027.529154121024, '0.5': -538.5330412762388, '0.85': -71.64610958335419} (all strongly negative)
- honest caveat: uncorrelated mean-field; correlation is worth order 0.01-0.05 Ha/e at rs 2,
  so this foothold is expected to fall to any correlated method. Submitted to open the row.

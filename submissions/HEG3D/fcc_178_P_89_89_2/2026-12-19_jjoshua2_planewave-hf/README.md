# Plane-wave HF first state — HEG3D/fcc_178_P_89_89_2

Parametric plane-wave Hartree-Fock Slater determinant for the 178-electron fcc HEG cell at rs 2.
The checkpoint stores only the occupied reciprocal lattice vectors per spin (~1 KB); the adapter
`heg_planewave_slater_parametric.py:build` reconstructs the determinant. First state on
this no-variational-bar row (only row: FN-DMC projected row 0.00892 Ha/e).

- analytic HF energy/electron: 0.05012578628884098 Ha (kinetic 0.2825950775076623 + exchange -0.1528392849841046 + Madelung/background xi -0.15926001246943333; closed shell)
- entrant energy is the exact Hartree-Fock expectation of this determinant, computed
  deterministically (verifier hf_energy identity), hence sigma_method deterministic with no
  samples; maintainer sampling should reproduce it within a few sigma
  (expected sigma ~1.17e-04 Ha/e at the standard budget, scaled from the fcc_54 entry)
- checks: checkpoint k-sets equal the verifier Fermi sea exactly; logpsi parity vs the
  verifier Slater model max rel. deviation 2.009e-13 on random configs;
  compression squeeze B maxima {'0.14': -3580.2476365445036, '0.5': -923.9557824052641, '0.85': -126.4957086895745} (all strongly negative)
- honest caveat: uncorrelated mean-field; correlation is worth order 0.01-0.05 Ha/e at rs 2,
  so this foothold is expected to fall to any correlated method. Submitted to open the row.

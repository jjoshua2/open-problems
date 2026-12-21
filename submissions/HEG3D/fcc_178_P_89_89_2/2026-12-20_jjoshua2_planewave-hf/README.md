# Plane-wave HF first state — HEG3D/fcc_178_P_89_89_2

Parameter-free plane-wave Hartree-Fock Slater determinant, N=178, rs=2.0, closed shell.
First state on this instance (no variational row; best other row is FN-DMC projected
0.00892 Ha/e). Entrant is 41206 uHa/e ABOVE the projected row —
uncorrelated mean field, submitted to open the variational row, expected to fall to any
correlated method.

- analytic HF energy/electron: 0.05012578628884104 Ha (kinetic 0.2825950775076623 + exchange -0.1528392849841046
  + Madelung/background xi -0.07963000623471664); deterministic, sigma_method deterministic
- direct MCMC cross-check (single-electron Metropolis, 192 recorded configs,
  ESS 119, acceptance 0.57): 0.048240 +- 0.002055 Ha/e,
  pull vs analytic -0.92 SE
- compression squeeze B_c maxima {'0.14': -3578.5931291561774, '0.5': -926.9474521321577, '0.85': -119.44436673655436} (all strongly negative)
- expected maintainer sigma ~1.17e-04 Ha/e (scaled from fcc_54 entry)
- local verifier light score not completed (disclosed); maintainer re-measurement decides

# Plane-wave HF first state — HEG3D/sc_114_P_57_57_0.5

Parameter-free plane-wave Hartree-Fock Slater determinant, N=114, rs=0.5, closed shell.
First state on this instance (no variational row; best other row is ph-AFQMC projected
3.48453 Ha/e). Entrant is 64674 uHa/e ABOVE the projected row —
uncorrelated mean field, submitted to open the variational row, expected to fall to any
correlated method.

- analytic HF energy/electron: 3.5492039287236294 Ha (kinetic 4.489359936352043 + exchange -0.5771556507234378
  + Madelung/background xi -0.36300035690497634); deterministic, sigma_method deterministic
- direct MCMC cross-check (single-electron Metropolis, 192 recorded configs,
  ESS 150, acceptance 0.57): 3.543969 +- 0.009911 Ha/e,
  pull vs analytic -0.53 SE
- compression squeeze B_c maxima {'0.14': -2023.1918698375048, '0.5': -536.8708582369134, '0.85': -66.50929160002528} (all strongly negative)
- expected maintainer sigma ~5.84e-04 Ha/e (scaled from fcc_54 entry)
- local verifier light score not completed (disclosed); maintainer re-measurement decides

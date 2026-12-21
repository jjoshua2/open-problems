# Plane-wave HF first state — HEG3D/sc_114_P_57_57_2

Parameter-free plane-wave Hartree-Fock Slater determinant, N=114, rs=2.0, closed shell.
First state on this instance (no variational row; best other row is ph-AFQMC projected
0.00487 Ha/e). Entrant is 40676 uHa/e ABOVE the projected row —
uncorrelated mean field, submitted to open the variational row, expected to fall to any
correlated method.

- analytic HF energy/electron: 0.04554599411489918 Ha (kinetic 0.2805849960220027 + exchange -0.14428891268085944
  + Madelung/background xi -0.09075008922624409); deterministic, sigma_method deterministic
- direct MCMC cross-check (single-electron Metropolis, 192 recorded configs,
  ESS 150, acceptance 0.57): 0.044237 +- 0.002478 Ha/e,
  pull vs analytic -0.53 SE
- compression squeeze B_c maxima {'0.14': -2023.1918698375048, '0.5': -536.8708582369134, '0.85': -66.50929160002528} (all strongly negative)
- expected maintainer sigma ~1.46e-04 Ha/e (scaled from fcc_54 entry)
- local verifier light score not completed (disclosed); maintainer re-measurement decides

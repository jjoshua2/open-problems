# Plane-wave HF first state — HEG3D/fcc_226_P_113_113_2

Parameter-free plane-wave Hartree-Fock Slater determinant, N=226, rs=2.0, closed shell.
First state on this instance (no variational row; best other row is FN-DMC projected
0.00202 Ha/e). Entrant is 39712 uHa/e ABOVE the projected row —
uncorrelated mean field, submitted to open the variational row, expected to fall to any
correlated method.

- analytic HF energy/electron: 0.04173224518332749 Ha (kinetic 0.2761072616316764 + exchange -0.1608366569334873
  + Madelung/background xi -0.07353835951486162); deterministic, sigma_method deterministic
- direct MCMC cross-check (single-electron Metropolis, 192 recorded configs,
  ESS 147, acceptance 0.58): 0.039137 +- 0.001348 Ha/e,
  pull vs analytic -1.93 SE
- compression squeeze B_c maxima {'0.14': -4895.9268153324965, '0.5': -1269.7574727359147, '0.85': -167.6362233203193} (all strongly negative)
- expected maintainer sigma ~1.04e-04 Ha/e (scaled from fcc_54 entry)
- local verifier light score not completed (disclosed); maintainer re-measurement decides

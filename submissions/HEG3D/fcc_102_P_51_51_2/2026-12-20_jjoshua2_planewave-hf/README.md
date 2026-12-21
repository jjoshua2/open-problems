# Plane-wave HF first state — HEG3D/fcc_102_P_51_51_2

Parameter-free plane-wave Hartree-Fock Slater determinant, N=102, rs=2.0, closed shell.
First state on this instance (no variational row; best other row is FN-DMC projected
0.00081 Ha/e). Entrant is 37898 uHa/e ABOVE the projected row —
uncorrelated mean field, submitted to open the variational row, expected to fall to any
correlated method.

- analytic HF energy/electron: 0.03870782348712956 Ha (kinetic 0.2761810576628113 + exchange -0.14160309454292613
  + Madelung/background xi -0.09587013963275562); deterministic, sigma_method deterministic
- direct MCMC cross-check (single-electron Metropolis, 192 recorded configs,
  ESS 132, acceptance 0.58): 0.036628 +- 0.001646 Ha/e,
  pull vs analytic -1.26 SE
- compression squeeze B_c maxima {'0.14': -1721.4315926232757, '0.5': -455.1735297724358, '0.85': -63.17918545962774} (all strongly negative)
- expected maintainer sigma ~1.54e-04 Ha/e (scaled from fcc_54 entry)
- local verifier light score not completed (disclosed); maintainer re-measurement decides

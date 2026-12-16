# Slater-Jastrow-backflow + reciprocal motion–amplitude layer on HEG2D/square_21_P_21_0_40

The starting state is patunz's merged Slater-Jastrow-backflow entry on this instance
(`2026-12-09_patunz_sjb`, checkpoint SHA-256
`7691f40509fdb0cc97fc38f7ab3bba83d26fee7f942179ff95cecbb632f685bd`, Apache-2.0), used
unchanged: no re-optimisation. The submitted checkpoint file re-saves those parameters
with the extended state's zero terms (`ps`, `w`) and the layer constant `layer_p = 3`
included, so the composed state has its own checkpoint; log psi is identical. On top of it sits one fixed
correction layer with no fitted parameters:

- a displacement field `D` in fractional (spacing) units, eight Euler steps
  `z <- z + D(z)/8`, applied to the whole wavefunction (the submitted state at
  position `y` evaluates the starting state at the inverse-mapped position `x`);
- an amplitude `A(x) = 3P + Q/3`, where `P = -tau * V_softened(x)` is the Ewald-summed
  softened pair potential (soft-core width `4 sqrt(tau)`), `Q = -L^2 ||D(x)||^2/(2 tau)`,
  `tau = (pi*26*50^2/(2*5382.305237705831)) * (rs/50)^(3/2)`, and the factor
  `p = 3 = 1 + rs/20` is the density rule `A = pP + Q/p` evaluated at rs = 40.

The field `D` and the constants above come from the research archive at
https://github.com/jjoshua2/open-problems/tree/heg2d-rs50-grouped/research/heg2d-rs50
(HEG2D-transfer / HEG2D-response / HEG2D-mixed), where the same fixed rule was tested
across sizes and densities before this cell was measured. The submitted `state.py` is a
self-contained packaging of that code; it reproduces the research adapter's log psi to
1.5e-14 on test configurations (erf/erfc are evaluated through the incomplete gamma
function, which lowers without `mhlo.erf` for the verifier's export allowlist; values
agree to 1.3e-15).

Compression safeguard: this family previously produced invalid entries through an
uncapped positive quadratic term that concentrates |psi|^2 on clustered configurations
local sampling misses (withdrawn PRs #15–#22). This state has no such term: the base
log|psi| is bounded above with a negative pair Jastrow at contact, `Q <= 0`, and `P` is
bounded. A compression screen `B_c = 2[log|psi(T_c x)| - log|psi(x)|] + 2N log c` on 256
archived configurations gave worst (largest) values from -2347 (c = 0.05) to -25
(c = 0.85), all far below the `P(B_c >= b) <= e^-b` bound.

## Measurement

`energy_per_site` and `sigma_per_site` come from the research archive's independent
paired measurement (seed 923000): 24 chains x 80 configurations sampled from the
starting state, reweighted to the corrected state (weight ESS 52%, split R-hat 1.009),
giving a saving of 27.60 ± 4.68 µHa/electron against the unchanged checkpoint and an
absolute estimate of -0.02448833 ± 0.00000652 Ha/electron; sigma is the chain-based
standard error. `log.txt` contains the verifier `logpsi-check` output (16
configurations, pass) and the compression screen. A full local verifier score was not
completed on our CPU-only host (memory limit); the state passes the verifier's export
and log-psi checks and is submitted for the maintainer's GPU re-measurement.

## AI involvement

AI systems working under the account owner's direction derived and tested the correction
layer, packaged this state, and prepared this entry; the owner approved the submission.
The starting checkpoint is patunz's (Claude Code), credited above.

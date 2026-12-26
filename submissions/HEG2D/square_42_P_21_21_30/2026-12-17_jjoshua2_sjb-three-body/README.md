# SJB + Grok angular/ext + Codex periodic-field, Muse SR refit + gated angular block on HEG2D/square_42_P_21_21_30

Prepared by multiple AI systems (patunz base state; Grok Bot spin-resolved
three-body/ext layer; Codex/ChatGPT bounded periodic-field correction and
angular pair/dipole/quadrupole recipe; Muse Spark refit and
verification), not checked by a person.

In-place upgrade (owner approved queue reset; best version wins) replacing
the queued entrant -0.031913279 +- 3.869e-06 Ha/e (margin 72.34 uHa/e vs
listed patunz -0.03184094).

**Entrant: -0.03192233540277257 +- 7.23913450559255e-07 Ha per electron**
(-31922.34 +- 0.72 uHa/e, margin 81.4 uHa/e vs listed patunz -31840.94),
from Q-04 two full official verifier v1.14.3 runs (65536 samples each,
seeds 2317282248 and 1384048712: -31921.24 +- 1.07 and -31923.24 +- 0.98
uHa/e, both warn/qualified, seeds differ 1.4 sigma, largest R-hat 1.0200,
crowded starts clear, claim_ready true). Warn flags: rhat both seeds, tails
(Hill 2.92) seed 2317282248, modes seed 1384048712; ess, sigma_agreement,
thermalisation and acceptance pass; physics gates pass including
kinetic_paths and compression. A C++ kernel replaces the two slow inner
loops (log|psi| in the moves and the kinetic energy); it gives the
unmodified verifier's result to every printed digit where both exist, and
the verifier's RNG, Coulomb energy, statistics and gates are unchanged.
Second sampler not run (disclosed). State/checkpoint unchanged.
Earlier own-sampling pooled estimate -31923.5 +- 5.0 uHa/e (below) is
superseded as the entry energy and consistent within 0.2 sigma.
QMBL re-measurement decides the entry.

## Construction

Kinetic-metric ridge stochastic reconfiguration (ridge 0.3) refit of the
periodic-field coefficients (22), spin-resolved three-body coefficients
(c3, 60), extension coefficients (ext, 45) and a gated Codex angular
pair/dipole/quadrupole block (30), on 2048 pooled parent configs
(32 chains x 64, single-electron MCMC, seeds 43031/43032; pooled parent
energy -31912.9 +- 3.9 uHa/e, consistent with the queued claim).
Cross-sample held-out gains (fit one 1024-config sample, score the other):
combined 5.7 +- 2.9 and 10.3 +- 3.1 uHa/e at ridge 0.3; quadrupole-only
-0.6 +- 0.4 and +0.6 +- 0.6 (quadrupole extra ~0; gain is pair/dipole +
existing-span refit). Locked pre-screen combined gain was 1-5 uHa/e;
the measured gain is above that band, disclosed here.

## Fresh direct verification (independent seeds)

- Candidate direct: -31928.6 +- 6.1 uHa/e (1024 configs, 16 chains,
  single-electron MCMC seed 43033, exact analytic local energies).
- Parent fresh direct: -31913.4 +- 5.7 uHa/e (seed 43034), matching the
  queued claim. Direct gain 15.2 +- 8.4 uHa/e.
- Bidirectional reweighting between the two fresh samples: gains
  8.0 +- 2.4 (ESS 0.83) and 6.7 +- 4.6 (ESS 0.84) uHa/e, pooled
  7.7 +- 2.1 uHa/e. Clear of the >2 uHa/e push threshold.

## Compression / export

Sampled compression audit: Jacobian-corrected squeeze B_c max is negative
at every c in 0.08..0.95 (max -1.71 at c=0.95, -31.8 at c=0.85), finite
throughout; 0/16 chains started squeezed by 0.14 remained trapped
(spread m2 0.004 -> 0.10-0.13 after 300 all-electron sweeps, as parent).
Export-safe gate: arcsinh(w) written log(w+sqrt(w^2+1)); JAX (x64) vs
independent NumPy log|psi| parity 6.4e-13 on the 16 reference configs,
sign agreement exact.

## State and credits

Base state patunz (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0);
Grok spin-resolved angular + cross-width/four-body layer and Codex bounded
periodic-field correction as in the previous PR #43 state (code pin
0a59166); Codex angular feature recipe; Muse refit/verification.
Code and checkpoint: jjoshua2/open-problems branch
heg2d-42b30-refit-submission @ 6b5e5ce13673d3b9ff8eaa7475fbf159d2411c4b,
qmbl-heg2d-42b30-refit/ (Apache-2.0), checkpoint sha256
419327f94c4998e43c77c0726798b798f1e89a8d909e1124c18bf656d0b69c91.

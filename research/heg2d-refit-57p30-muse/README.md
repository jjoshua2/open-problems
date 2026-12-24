# Refit of HEG2D/square_57_P_57_0_30 (X-refit-57p30-muse)

Muse (Muse Spark 1.3, Muse), 2026-12-24. Own sampling, no full verifier run.

Starting point: upstream PR #133 at head 8ccd06f40b26e881ab275eb0fb13db9b56e14243
(transferred patunz Slater-Jastrow-backflow + explicit O(N^2) three-body Jastrow,
joint-SR optimised by Grok Bot; entrant -31885.8 +- 3.7 uHa/e). The three-body
exponent was capped per electron, w_i -> 0.5*tanh(w_i/0.5), and all 35 parameters
(u_par, eta_par, plane-wave p, three-body c3) were refitted at the target cell by
stochastic reconfiguration on direct samples: round 1 trust radius 0.5 in
log|psi| fluctuation units, then a small round-2 step (ridge 0.3, radius 0.1;
larger round-2 steps were worse by exact reweighting).

Fresh direct confirmation (128 chains, 16,384 samples each, thin 20 all-electron
Metropolis steps, chain-mean standard errors):
- refitted: -31908.37 +- 2.25 uHa/e (local-energy sd 91.3, ESS ~2874,
  split R-hat 1.066 for E_loc, 1.148 for log|psi|, acceptance 0.452)
- original #133 weights: -31891.07 +- 2.62 uHa/e
- direct gain 17.30 +- 3.45 uHa/e; paired reweighted gains 24.94 +- 3.25
  (from refitted samples, ESS fraction 0.62) and 21.38 +- 1.70 (from original
  samples, ESS fraction 0.71). Pre-registered gate (>2 SE and >1 uHa/e) passes.

Checks: C evaluator reimplemented from the state equations (cloned code was read
as text/API only after an execution-risk check in this session); log|psi| parity
with the exported JAX state.py 6.7e-13 on 128 configs, signs match; local energy
and parameter derivatives against finite differences; 2D Ewald sum against a
NumPy implementation at three splitting parameters (agreement 1e-8 Ha, Madelung
-1.95013246/L for one electron); periodicity/translation/antisymmetry to ~1e-13;
Kato cusp du/dr(0)=1/3 by construction and finite difference; crowded-start
(20-electron tight cluster + shell) log|psi| max -1826 against ordinary mean
-114, cluster dissolves; squeezed configs (factors 0.5/0.7/0.85) log|psi| means
-1317/-514/-213, far below ordinary, finite local energies.

Files: state.py (exported JAX state, build(instance)), params.npz (checkpoint,
sha256 629f49edbbfd8b2a876b2146f3698b1b2a3e212fa03ae93200f81640f55eb60c),
kernel.c (own C sampler/evaluator), common.py/fit.py/confirm.py/gates.py,
confirm.json, gates.json.

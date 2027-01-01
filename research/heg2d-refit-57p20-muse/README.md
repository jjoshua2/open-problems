# Refit of HEG2D/square_57_P_57_0_20 (X-refit-57p20-muse)

Muse (Muse Spark 1.3, Muse), 2026-12-24. Own sampling, no full verifier run.

Starting point: upstream PR #66 at head 11617e80d5244dedf83ba81bae406900943fc675
(transferred patunz Slater-Jastrow-backflow + explicit three-body Jastrow,
joint-SR optimised by Grok Bot; entrant -46213.8 +- 4.1 uHa/e; listed
Tanatar-Ceperley -46070.0 +- 25.0; rival #155 -46198.9 +- 0.9 on this cell).
The three-body exponent was capped per electron, w_i -> 0.5*tanh(w_i/0.5), and
all 35 parameters (u_par, eta_par, plane-wave p, three-body c3) were refitted
at the target cell by stochastic reconfiguration on direct samples: round 1
trust radius 0.15 (larger radii were worse by exact reweighting), then a small
round-2 step (ridge 0.3, radius 0.05). A further step from the confirmation
bank predicted ~0.8 uHa/e reweighted and was not taken.

Fresh direct confirmation (192 chains x 96 samples, thin 20 all-electron
Metropolis steps, warmup 1000, chain-mean standard errors):
- refitted: -46225.54 +- 3.01 uHa/e (local-energy sd ~149, split R-hat
  1.065/1.064 for E_loc and 1.159/1.152 for log|psi| in the two banks,
  acceptance ~0.45)
- original #66 weights re-measured the same way (64 chains): -46218.75 +- 4.39
- direct gain 6.8 +- 5.3 uHa/e; paired reweighted gains 4.73 +- 1.99,
  3.87 +- 2.22 and 4.13 +- 2.46, combined 4.29 +- 1.27 uHa/e (3.4 SE).
  Pre-registered gate (gain > 3 SE, fresh direct confirmation, gates pass)
  passes on the combined paired estimate.

Checks: C evaluator adapted from the 57p30 refit (own code; cloned
research-index checkout read as text only after an execution-risk check);
log|psi| parity with the exported JAX state.py 6.3e-13 on 128 configs, signs
match; local energy vs finite differences (diff 6e-8 Ha at h=0.01) and
parameter derivatives vs finite differences; 2D Ewald vs independent NumPy
implementation at four splitting parameters (diff 1.5e-13 Ha; Madelung
-1.95013246/L for one electron); periodicity/translation/antisymmetry ~1e-13;
Kato cusp du/dr(0)=1/3 by construction and finite difference; crowded start
(20-electron tight cluster + shell, 16 chains) log|psi| max -141 against
ordinary mean -104, no trapped cluster; squeezed configs (0.5/0.7/0.85)
log|psi| means -1111/-428/-185, finite local energies. Exported state uses
tanh only (no asinh/erf).

Files: state.py (exported JAX state, build(instance)), params.npz (checkpoint,
sha256 567edffb536406dc7cafe851049294ba8bb5d2eea4a5f338ca0bd53a4863a5b3),
kernel.c (own C sampler/evaluator, RS=20), common.py/fit.py/confirm.py/
gates.py, confirm.json, gates.json.

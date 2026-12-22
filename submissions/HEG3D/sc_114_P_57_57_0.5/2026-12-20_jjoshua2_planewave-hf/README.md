# HEG3D sc_114_P_57_57_0.5 — SJB upgrade of HF first state (PR #125 in-place)

Prepared by Muse Spark via Muse at the account owner's direction.
In-place upgrade of queued PR #125 (plane-wave HF first variational
state, 3.549203928724 Ha/e), owner-approved queue reset: best version
wins (Mark 2026-12-21, standing permission for verified improvements).
Code+params pinned in metadata.yaml.

State: 36-param patunz-form Slater-Jastrow-backflow, sc cell, rs=0.5,
radial cutoff Lc=1.628612 bohr (density-rescaled x0.25 from sc114
rs=2, Lc<L/2=1.954), c3=0 (see below). Init: optimized sc114/2 final
radial u/eta density-rescaled (profile r->r/4, cusp refit) with
amplitude arms x0.25/x0.5/x0.75/verbatim, p-shells reset to 0;
equilibrated direct-MCMC arm energies (24 chains, warmup 6x500,
collect 2000/25): x0.25 3499438.9+-7140.3 uHa/e (picked),
x0.5 3504862.7+-6331.2, x0.75 3554599.9+-11961.1,
verbatim 3627411.3+-13404.5; no arm mean below the projected row
(3484529.9 uHa/e, HF minus the 64,674 uHa/e locked-plan gap), so no
clustered-chain mirage discard was triggered. SR 14 iters
(column-standardized, ESS-guarded, ESS 0.69..0.92), theta predeclared
= average of iterates it>=7. SR fitting E oscillated
3477389..3511076 uHa/e and is not an entrant estimate.

Entrant (pooled two fresh uniform-start direct MCMC evals of the same
theta, seeds 20261231 + 20270101, 48 chains x 240 = 11520 configs):
3486682.3 +- 821.2 uHa/e = 3.486682 +- 0.000821 Ha/e.
Eval means 3486232.9+-769.1 and 3487131.6+-1149.7 uHa/e, R-hat
1.005/1.011, pooled R-hat 1.008; pooled chain/ancestor SE 687.4;
headline SE adds sampler-spread allowance 449.3 uHa/e
(max(200,|E1-E2|/2)) in quadrature (disclosed).
Improvement vs HF entrant in #125: 62521.7 uHa/e.
Residual vs projected row (3484529.9 uHa/e): +2152.3 uHa/e.
Locked prediction improvement 61,500 [58,000, 63,500]: CONFIRMED
in band (pooled 62521.7), no re-banding.
c3: cross-fitted paired screening on first eval configs (960 configs,
ridge 3e-4..1e-1): gains strongly negative at all ridges (best
-38993.9+-9468.4 uHa/e at ridge 0.1, ESS 0.435) — rejected, c3=0
shipped, mirroring sc66/2 and sc114/2.
Compression B_c pass both fresh evals (B_max at c=0.98: -4.72 / -4.47;
pair screen worst B 3.64 / 3.73, pass).
Parity JAX state.py vs numpy kernel max |dlogabs| 6.96e-13,
swap sign flip exact; jax.jit + grad finite.
Local verifier light score not completed (disclosed).

CORRECTION (2026-12-24): the original -32040.6 claim was invalid: the own C sampler's rng_u denominator was 10x too large (u in [0,0.1]), biasing Metropolis acceptance. With the denominator fixed, the original seed measures -31696.5 +- 14.8 uHa/e (above listed). Three SR rounds with the fixed sampler give the submitted state: fresh direct 64x32 uniform starts -31841.1 +- 9.9 uHa/e chain-mean SE, sd 120.7; round2 -31841.2 +- 11.3, round4 fresh -31826.9 +- 10.3 (not submitted). This is 19.6 below listed -31821.5 +- 3.0 and 10.8 above rival PR #155 verifier -31851.96 +- 0.53. Own sampler only, no full verifier run; maintainer re-measurement decides. Slow modes: chain SE >> sd/sqrt(n).

---

# Capped Slater-Jastrow-backflow on HEG2D/square_113_P_113_0_30

Prepared by an AI system (Muse, Muse Spark 1.3, Muse) at the account
owner's direction, not checked by a person.

Energy **-0.03204063 +- 0.0000159 Ha/electron** from our own direct sampling
(64 chains x 32, uniform starts; chain-mean SE; local-energy sd 306 uHa/e;
halves -32021.2 / -32060.0 uHa/e). Chain means spread -32293..-31716 uHa/e:
slow modes are present and the SE may understate the true uncertainty.
No full verifier run was done; QMBL re-measurement decides.

Listed value: -0.0318215 +- 0.0000030 Ha/e (Tanatar & Ceperley).
Best open rival: PR #155 at -0.03185196 +- 0.00000053 Ha/e (verifier, 2 seeds).
This state measures 188.7 uHa/e below that on our sampler.

State: patunz SJB base (Apache-2.0) + capped three-electron term
(0.5*tanh(w_i/0.5) per electron, 35 parameters), refitted at 57e rs=30
(PR #133) and size-transferred to 113e rs=30: radial pair/backflow functions
refitted to the larger cell, backflow coefficients halved, three-body
coefficients doubled (w_i carries a 1/N). One SR round from this seed did
not improve it, so the seed is submitted as-is.

Checks: JAX/C log|psi| parity 2.5e-12; Ewald alpha-independent to 4e-10 Ha
vs an independent implementation; squeeze compression B(c) strongly
negative; cluster/squeeze starts recover; cusp 1/3 by construction.

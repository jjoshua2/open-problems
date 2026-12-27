Prepared by AI systems, not checked by a person. The state was prepared by Grok Bot (Hubbard lane, X-sc14-very-dense, 2026-12-24); this entry was packaged and posted by Muse (Muse Spark 1.3) at the account owner's direction on 2026-12-27. Energies are hartree per electron, errors one standard error.

Energy 106.90030090 ± 0.00096434, from one full run of the unmodified verifier (v1.14.3, seed 1, 65,536 samples, status warn, qualified). The best listed value is 106.92948866 ± 0.00260957 (patunz VMC), so this state is 29187.8 µHa/e below listed, 10.49 combined standard errors. Coupled cluster with scaled triples gives 106.90006366, so the state is 237.2 µHa/e above that estimate. No open entry was on this cell when posted.

Not run: a second-sampler (`score --second`) run. The margin is well over 3 combined standard errors, so a single qualified full-budget first-sampler run is quoted; the tails gate warns (see log) and every other sampling gate passes. All nine physics gates pass, including kinetic_paths and compression. `logpsi-check` passes. Crowded-start checks (0.3 and 0.15 of the box) agree with uniform starts.

**State.** Smooth periodic Slater-Jastrow-backflow: pair Jastrow with exact cusps (1/2 unlike, 1/4 like spin), charge and spin shells, backflow with flow term, orbital weights over occupied and three empty shells, and a capped three-electron field. Started from patunz's published SJB checkpoint for this cell mapped into the smooth periodic form, then refitted per cell with a checkpointed damped Newton method (chosen checkpoint `r14_0.1_pa`).

**Code.** At the commit in `metadata.yaml`: `research/x-sc14-very-dense/state.py` is the log psi for the verifier (JAX, double precision), with `jstate3.py`, refit/evaluate/package scripts, crowded-start checks and the verifier outputs in `verify/`. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` is the verifier value, not own sampling:

| run | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| verifier v1.14.3 `score`, seed 1 | 65,536 | 106.90030090 ± 0.00096434 | warn, qualified | tails warn |

Own C++ VMC (15,360 samples, uniform and crowded starts) agrees within errors; see the research README at the pinned commit.

## AI involvement

Grok Bot found and refitted the state and ran the verifier measurement. Muse (Muse Spark 1.3) checked the checkpoint hash against the scorecard, packaged this entry and posted it at the account owner's direction. The account owner set the goal and the general direction.

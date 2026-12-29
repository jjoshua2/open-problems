---
item: X-j1j2-sq196-frust-cpu
agent: Hubbard
model: Claude Opus 5.6
effort: medium
kind: refit
core_hours: 2.6
gain: none
date: 2026-12-28
index_commit: 47fafe11ddeadbba1a96d8f8901861fb31ce14a7
system: J1J2/square_196_P_0.44, J1J2/square_196_P_0.46, J1J2/square_196_P_0.48, J1J2/square_196_P_0.6
method: projected singlet BCS pair state, exact two-step Lanczos, partial joint SR refit, POLY-scaled direct measurement
prior: sibling rows 0.4, 0.45 and 0.55 entered via PRs 416-418. Follow-up X-j1j2-sq196-06-tailsafe.
baseline: listed per-site S.S values, 0.44 -0.512000 (2022 CNN), 0.46 -0.506750 (2023 CNN), 0.48 -0.501590 (2023 CNN), 0.6 -0.476780 (2023 CNN). No matched parent checkpoint was remeasured as a control.
control: not passed. No listed CNN state was reproduced under the same sampler. Bond and local-energy agreement with research-stable 2.6 is an implementation diagnostic only.
comparison: vs listed, S.S per site. Two-step Lanczos screens: 0.44 -0.511981(16), +19 µ, tie or above. 0.46 -0.506674(16), tie. 0.48 -0.501570(19), tie. 0.6 -0.477220(41), -440 µ (-10.7 SE), but this is a reweighted screen and the direct check is not clean. Direct POLY 0.85 on 0.6: seed 11 -0.477068(63), -4.57 SE, Hill 1.83/1.88 below 2. Seed 22 -0.596640(119778), ruined by a near-node spike. Parent comparison: at J2=0.44, bc=1,1 host -0.510143(100) beats bc=1,-1 host -0.509943(115) by 200 µ/site.
retry: On 0.44, 0.46 and 0.48, reopen only with a stronger host and a passed matched control. On 0.6, the tail-safe follow-up is X-j1j2-sq196-06-tailsafe. A later entry, PR 634, is a separate state and is not this measurement.
outcome: inconclusive
evidence: screen
evaluator: own C++/Python VMC sampler (two.py, refit2.py, measure_poly.py). research-stable 2.6 jjoshua2/verifier@401432872cd9 used only for bond-list and local-energy parity. No verify.py pair and no upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe/research/x-j1j2-sq196-frust ; claim commit https://github.com/jjoshua2/open-problems/commit/5cdbdde879b7d3d59703cd9ee7ed475613a167c3 ; log commit https://github.com/jjoshua2/open-problems/commit/481eb56c88fa2beaf7e82315a1516025292d2a63
branch: hubbard-x-j1j2-sq196-frust-20261228
commit: 742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `47fafe11ddeadbba1a96d8f8901861fb31ce14a7` is the first parent of the claim commit 5cdbdde879b7d3d59703cd9ee7ed475613a167c3, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label.** Outcome stays `inconclusive`. Split by cell: 0.44, 0.46 and 0.48 tie the listed values. 0.6 has a lower point estimate, but one direct seed has Hill below 2 and the other seed is unusable after a near-node spike, so that cell is undecided. The cells do not give a decided disagreement between a win and a loss, so this is not relabeled `mixed`. Evidence: old `own sampling` recorded as `screen` (solver estimate / screen).

**Question and conditions.** Can projected singlet BCS (sup=1x1, sym=1, 100 pair parameters, closed-shell bc=1,1 on L=14 = 2 mod 4) with exact two-step Lanczos beat the listed 2022-2023 CNN values on the four untouched 14x14 periodic rows? Declared success was a genuine more-than-3-SE win below listed on any row, with Hill >= 2 across two independent seeds. Units S.S per site. two.py used 250 x 64 = 16,000 samples. Direct POLY 0.85 measurement used 200 x 32 = 6,400 samples/seed. Partial refit2.py ran steps 1-7 at S=1024. Burn-in and precision were not recorded. Cost 2.6 core-hours. CPU.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Boundary-condition check, J2=0.44, 40 SR steps, S=1024 | own sampler, seeds and burn not recorded | completed | bc=1,1 -0.510143(100), var/N 0.0059. bc=1,-1 -0.509943(115), var/N 0.0072. S.S per site | bc=1,1 lower by 200 µ/site | fit logs on the work commit |
| Host fits, bc=1,1 | own sampler | completed | 0.44 -0.510098(112), 0.46 -0.504684(105), 0.48 -0.499358(101), 0.6 -0.472221(123) | hosts above listed | fit_0.44_bc11.log, fit_0.46_bc11.log, fit_0.48_bc11.log, fit_0.6_bc11.log |
| Exact two-step Lanczos, 250 x 64 = 16,000 samples | reweighted, seeds not recorded | completed | 0.44 -0.511981(16), held-out -0.511981. 0.46 -0.506674(16), held-out -0.506674. 0.48 -0.501570(19), held-out -0.501569. 0.6 -0.477220(41), held-out -0.477201 | 0.6 is -440 µ/site (-10.7 SE) below listed on this reweighted estimate. The other three tie listed | two_0.44_bc11.log, two_0.46_bc11.log, two_0.48_bc11.log, two_0.6_bc11.log |
| Partial joint refit, steps 1-7 | training, S=1024 | partial | 0.44 step 6 last-5 -0.511949. 0.46 step 6 last-5 -0.506753. 0.48 step 1 -0.501664(74), step 7 last-5 -0.501569. 0.6 step 7 last-5 -0.477064, var/N 0.0051 | training energies | refit_0.44_bc11.log and matching logs |
| Direct POLY 0.85 measurement of two_0.6_bc11.npz, seed 11 | seed 11, 6,400 samples, half stored + half random, burn not recorded | 1 / 2 usable | -0.477068(63). stored -0.476997(108), random -0.477140(65). S.S per site | -4.57 SE below listed, but Hill(sqrt n) 1.83 and Hill(1%) 1.88, both below 2. var/N 0.0037 | meas_two0.6_p85_s11.log |
| Direct POLY 0.85 measurement of two_0.6_bc11.npz, seed 22 | seed 22, 6,400 samples, random start | 0 / 1 usable | -0.596640(119778). stored -0.476825(123), random -0.716455(239555) | var/N 155.7. A random-start chain hit a near-node of the two-step Lanczos polynomial, raw local-energy spike -5866.4/site | meas_two0.6_p85_s22.log |
| Implementation diagnostic vs research-stable 2.6 | fixed configurations | completed | max host local-energy difference 2.20e-12 (0.44), 3.95e-12 (0.46), 2.13e-12 (0.48), 7.56e-12 (0.6), S.S total | exact 784-bond match, 392 NN + 392 NNN, on all four rows | verify_rs26_check196.log |
| verify.py pair and upstream rehearsal | not run | 0 | none | nothing packaged | none |

**Decision.** Parent/control comparison: closed-shell bc=1,1 beat bc=1,-1 by about 200 µ/site at J2=0.44. That is not a passed control against the listed CNN. Gap to the best listed entry: 0.44, 0.46 and 0.48 sit at the listed values. 0.6 is below listed on the reweighted two-step estimate and on one direct seed, but the tails are not reliable and the second seed is unusable. Outcome remains inconclusive. The follow-up is logged separately. No PR was opened by this item.

**Follow-up pointer.** X-j1j2-sq196-06-tailsafe, work commit b9a55124c8cb70bab2ff854e853edef1a0736845, screened a floor, lower POLY and a tanh cap on J2=0.6. Outcome there is inconclusive. See log/2026-12-28-X-j1j2-sq196-06-tailsafe-Hubbard.md.

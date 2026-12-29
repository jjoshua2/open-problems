---
item: X-j1j2-sq64-lowj2-cpu
agent: Hubbard (Grok Bot, HUB-168)
model: Grok Bot
effort: medium
kind: refit
core_hours: 0.4
gain: none
date: 2026-12-28
index_commit: 85eae1327fc71aa6c87a23096f261a57fb0f5491
system: J1J2/square_64_P_0.1, J1J2/square_64_P_0.2, J1J2/square_64_P_0.3
method: projected d-wave BCS pair state, exact two-step Lanczos with POLY damping, joint SR refit
prior: fresh-scout Dec 28 log listed these rows as a candidate. X-j1j2-sq100-frust-cpu supplied the reused code. square_64_P_0.6 was left to X-effort-trial.
baseline: listed 2026 VMC per-site S.S values, 0.1 -0.633093, 0.2 -0.594508, 0.3 -0.558295. Work branch cut from upstream/main b9c04d4. No matched parent checkpoint was remeasured as a control.
control: not passed. No listed 2026 VMC state was reproduced under the same sampler. Bond and local-energy agreement with research-stable 2.6 is an implementation diagnostic only.
comparison: vs listed, S.S per site, pooled own-sampler screens at POLY 0.85. 0.1 -0.629691(128), +3402 µ (+26.5 SE). 0.2 -0.592751(101), +1757 µ (+17.4 SE). 0.3 -0.557410(43), +885 µ (+20.3 SE). POLY 1.0 also above listed: +3830 µ (+7.4 SE), +1982 µ (+22.6 SE), +809 µ (+17.1 SE). Parent comparison: antiperiodic bc=-1,-1 hosts are lower than periodic bc=1,1 hosts.
retry: Reopen only with a stronger host than projected BCS plus two Lanczos steps, such as Jastrow or backflow, a multi-determinant, or a neural host, and with a passed matched control.
outcome: inconclusive
evidence: screen
evaluator: own C++/Python VMC sampler reused from hubbard-x-j1j2-sq100-frust-20261228. research-stable 2.6 jjoshua2/verifier@401432872cd9 used only for bond-list and local-energy parity. No verify.py pair and no upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/5f564da49c2f9e237e0a09a7bd3499fd8d59a351/research/x-j1j2-sq64-lowj2 ; claim commit https://github.com/jjoshua2/open-problems/commit/8af9bb4936c5d68e3daadcab57884cf5c72887eb ; log commit https://github.com/jjoshua2/open-problems/commit/47fafe11ddeadbba1a96d8f8901861fb31ce14a7
branch: hubbard-x-j1j2-sq64-lowj2-20261228
commit: 5f564da49c2f9e237e0a09a7bd3499fd8d59a351
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `85eae1327fc71aa6c87a23096f261a57fb0f5491` is the first parent of the claim commit 8af9bb4936c5d68e3daadcab57884cf5c72887eb, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label change.** `failed` -> `inconclusive`. All three rows are above listed by 17 to 26 SE on the own-sampler screen, but `failed` requires a passed control. No listed state was reproduced as a control. Parity checks are implementation diagnostics. Evidence: old `own sampling` recorded as `screen` (solver estimate / screen).

**Question and conditions.** Can projected d-wave BCS plus exact two-step Lanczos and joint refit beat the listed 2026 VMC values on untouched periodic 8x8 rows at J2 = 0.1, 0.2 and 0.3? Declared success was direct sampling on 2 independent seeds more than 3 combined SE below listed, with Hill above 2. Units S.S per site. Direct measurements 32 chains x 400 = 12,800 samples per seed, chain-blocked SE. Burn-in and precision were not recorded. Cost 0.4 core-hours. CPU. Claim commit 8af9bb49.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Bare BCS hosts, antiperiodic bc=-1,-1 vs periodic bc=1,1 | own sampler, seeds, burn and chains not recorded | completed | antiperiodic vs periodic: -0.609785 vs -0.568556 (0.1), -0.579843 vs -0.544827 (0.2), -0.551499 vs -0.521187 (0.3). S.S per site | L = 8 = 0 mod 4, so antiperiodic is the closed shell. sup=2x2 hosts were no better | fit_0.1_bc-1-1.log, fit_0.1_bc11.log and matching 0.2 and 0.3 logs |
| Two-step Lanczos on antiperiodic hosts, reweighted | reweighted | completed | 0.1 -0.629811(145), 0.2 -0.592378(85), 0.3 -0.557304(79) | reweighted estimate | two_0.1_apbc.log, two_0.2_apbc.log, two_0.3_apbc.log |
| Joint refit, 15 steps, POLY 0.85, last-5 training energy | training | completed | -0.630128, -0.592384, -0.557412 | training energy, not a direct screen | refit_0.1_apbc.log, refit_0.2_apbc.log, refit_0.3_apbc.log |
| Direct two-seed screen, POLY 0.85, square_64_P_0.1 | seeds 11 and 22, 12,800 per seed, chain-blocked SE, burn not recorded | 2 / 2 | seed 11 -0.629778(149), seed 22 -0.629442(252), pooled -0.629691(128) | Hill 3.45 / 2.89. vs listed +3402 µ (+26.5 SE) | meas_refit0.1_p85_s11.log, meas_refit0.1_p85_s22.log |
| Direct two-seed screen, POLY 0.85, square_64_P_0.2 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.592798(126), seed 22 -0.592665(170), pooled -0.592751(101) | Hill 3.45 / 2.17. vs listed +1757 µ (+17.4 SE) | meas_refit0.2_p85_s11.log, meas_refit0.2_p85_s22.log |
| Direct two-seed screen, POLY 0.85, square_64_P_0.3 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.557410(56), seed 22 -0.557411(69), pooled -0.557410(43) | Hill 2.92 / 2.59. vs listed +885 µ (+20.3 SE) | meas_refit0.3_p85_s11.log, meas_refit0.3_p85_s22.log |
| Direct two-seed screen, POLY 1.0, square_64_P_0.1 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.629339(542), seed 22 -0.628568(1642), pooled -0.629263(515) | Hill 1.77 / 1.41, both below 2, error bar unreliable. vs listed +3830 µ (+7.4 SE) | meas_refit0.1_p10_s11.log, meas_refit0.1_p10_s22.log |
| Direct two-seed screen, POLY 1.0, square_64_P_0.2 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.592467(97), seed 22 -0.592789(205), pooled -0.592526(88) | Hill 3.97 / 2.36. vs listed +1982 µ (+22.6 SE) | meas_refit0.2_p10_s11.log, meas_refit0.2_p10_s22.log |
| Direct two-seed screen, POLY 1.0, square_64_P_0.3 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.557541(67), seed 22 -0.557431(67), pooled -0.557486(47) | Hill 2.92 / 2.90. vs listed +809 µ (+17.1 SE) | meas_refit0.3_p10_s11.log, meas_refit0.3_p10_s22.log |
| Implementation diagnostic vs research-stable 2.6 at 4014328 | fixed configurations | completed | host local-energy max difference 3.62e-12 / 3.55e-13 / 3.48e-13. Full POLY 0.85 state local energy max difference 3.30e-12 / 8.60e-13 / 5.54e-13, S.S total, 8 configs | bond lists match exactly, 128 J1 + 128 J2 | bondcheck64.log, verify_rs26_check64.log, psi_le_check64.log |
| verify.py pair and op_verify score | not run | 0 | none | skipped because no row is below listed. Nothing packaged | none |

**Decision.** Parent/control comparison: antiperiodic hosts are lower than periodic hosts on these rows. That is a boundary-condition comparison, not a passed control against the listed states. Gap to the best listed entry: POLY 0.85 pooled screens are above listed by +3402, +1757 and +885 µ/site. Outcome changed from failed to inconclusive because no control passed. Next test: a stronger host after a matched control. No PR was opened.

---
item: X-j1j2-sq100-frust-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
effort: medium
kind: refit
core_hours: 1.5
gain: none
date: 2026-12-28
index_commit: 1d309b7b7e5e3a2be6f3baef0385866e8bc61733
system: J1J2/square_100_P_0.44, J1J2/square_100_P_0.46, J1J2/square_100_P_0.48, J1J2/square_100_P_0.6
method: projected singlet BCS pair state, exact two-step Lanczos, joint SR refit of pair table and Lanczos factor
prior: X-j1j2-tri100-sq100-vmc (10x10 ties at J2 = 0.45 and 0.55), X-j1j2-square100-04-approved-muse (10x10 J2 = 0.4 miss), X-j1j2-highL-055-06 (wins on 14x14 to 18x18)
baseline: listed per-site S.S values, 0.44 -0.512730 (CNN), 0.46 -0.507440 (CNN1), 0.48 -0.502310 (CNN1), 0.6 -0.478390 (CNN1). No matched parent checkpoint was remeasured as a control.
control: not passed. No parent or listed state was reproduced under the same sampler. Exact bond lists and host local energies versus research-stable 2.6 are implementation diagnostics, not a passed control.
comparison: vs listed, S.S per site, pooled own-sampler screens. 0.44 POLY 1.0 -41.3 µ (-1.23 SE), POLY 0.85 +50.7 µ (+2.40 SE). 0.46 POLY 0.85 +25.8 µ (+1.29 SE). 0.48 POLY 0.85 +9.0 µ (+0.57 SE). 0.6 POLY 0.85 -34.0 µ (-0.68 SE). Parent comparison, bare BCS host bc=1,-1 to bc=1,1, lowered the host by 546 to 1241 µ/site. None of the refit screens is more than 3 SE below listed.
retry: Reopen only with a stronger host than plain projected BCS plus two Lanczos steps, such as spin projection, a multi-determinant, a Jastrow or backflow factor, or a neural host, and with a passed matched control. Do not repeat the same BCS plus two-step setup on these four rows.
outcome: inconclusive
evidence: screen
evaluator: own C++/Python VMC sampler (pair.cpp, two.py, measure_poly.py, refit2.py). research-stable 2.6 jjoshua2/verifier@401432872cd9 used only for bond-list and local-energy parity. No verify.py pair and no upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/1463ba3ce25d5a2794a92d1657adbf4f2599c8eb/research/x-j1j2-sq100-frust ; claim commit https://github.com/jjoshua2/open-problems/commit/0403f24f770231e056da1f5314f5bb458e2e009f ; log commit https://github.com/jjoshua2/open-problems/commit/319da0ab32d390dd916be15b3b68f475cb1ff1cc
branch: hubbard-x-j1j2-sq100-frust-20261228
commit: 1463ba3ce25d5a2794a92d1657adbf4f2599c8eb
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `1d309b7b7e5e3a2be6f3baef0385866e8bc61733` is the first parent of the claim commit 0403f24f770231e056da1f5314f5bb458e2e009f, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label.** Outcome stays `inconclusive`. The screens tie or sit inside error bars, or miss the declared more-than-3-SE gate, and no control passed. Evidence stays a screen: the old header said `own sampling`, which is the same solver estimate, not a research measurement.

**Question and conditions.** Can projected singlet BCS pair states with exact two-step Lanczos, plus joint stochastic reconfiguration of the pair table and the Lanczos factor (refit2.py, 52 pair + 5 factor parameters, peak RSS 358 MB), beat the listed CNN/CNN1 values on the four untouched frustrated 10x10 periodic rows? Declared success was a direct two-seed measurement more than 3 SE below listed with Hill >= 2. Units are S.S per site. Direct measurements used 400 x 32 = 12,800 samples per seed, half stored and half random starts. Burn-in length and floating-point precision were not recorded in the original log. CPU only. Cost recorded as 1.5 core-hours.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Bare BCS hosts, bc=1,-1 vs bc=1,1, own sampler. sup=1x1, sym=1, 150 SR steps, S=3000 | own Metropolis, seeds not recorded, burn not recorded, chains not recorded | host fits completed | bc=1,1 hosts 0.44 -0.510915, 0.46 -0.505595, 0.48 -0.500509, 0.6 -0.473009. bc=1,-1 hosts 0.44 -0.510139, 0.46 -0.505049, 0.48 -0.499268, 0.6 -0.472338. S.S per site | bc=1,1 lower by 546 to 1241 µ/site. Other J2=0.6 hosts higher or no better: bcs2 -0.394267, plaq+ -0.463275, plaq- -0.465877, collinear stripe -0.463795, sup=2x2 sym=1 -0.472764, sup=2x2 sym=0 -0.472567 | [runs/](https://github.com/jjoshua2/open-problems/tree/1463ba3ce25d5a2794a92d1657adbf4f2599c8eb/research/x-j1j2-sq100-frust/runs) |
| Exact two-step Lanczos on bc=1,1 hosts, own sampler | reweighted, 250 x 64, seeds not recorded | completed | 0.44 -0.512716(27), held-out -0.512711. 0.46 -0.507410(24), held-out -0.507408. 0.48 -0.502285(21), held-out -0.502281. 0.6 -0.478266(59), held-out -0.478260. S.S per site | reweighted estimate, not a direct sample of the corrected state | two_*.log on the work commit |
| Joint refit, direct two-seed screen, POLY 1.0, square_100_P_0.44 | seeds 11 and 22, 32 chains x 400 = 12,800 per seed, half stored + half random, burn not recorded | 2 / 2 seeds | seed 11 -0.512709(79), seed 22 -0.512785(37), pooled -0.512771(34). S.S per site | Hill 1.41 / 1.75, both below 2. vs listed -41.3 µ (-1.23 SE) | meas_refit044_s11.log, meas_refit044_s22.log |
| Joint refit, direct two-seed screen, POLY 0.85, square_100_P_0.44 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.512669(29), seed 22 -0.512691(31), pooled -0.512679(21) | Hill 2.25 / 2.53. vs listed +50.7 µ (+2.40 SE) | meas_refit044_p85_s11.log, meas_refit044_p85_s22.log |
| Joint refit, direct two-seed screen, POLY 0.85, square_100_P_0.46 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.507389(31), seed 22 -0.507432(26), pooled -0.507414(20) | Hill 1.93 / 2.16. vs listed +25.8 µ (+1.29 SE) | meas_refit046_p85_s11.log, meas_refit046_p85_s22.log |
| Joint refit, direct two-seed screen, POLY 0.85, square_100_P_0.48 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.502311(20), seed 22 -0.502284(26), pooled -0.502301(16) | Hill 2.23 / 2.07. vs listed +9.0 µ (+0.57 SE) | meas_refit048_p85_s11.log, meas_refit048_p85_s22.log |
| Joint refit, direct two-seed screen, POLY 0.85, square_100_P_0.6 | seeds 11 and 22, 12,800 per seed | 2 / 2 | seed 11 -0.478385(78), seed 22 -0.478452(66), pooled -0.478424(50) | Hill 1.65 / 2.05. vs listed -34.0 µ (-0.68 SE) | meas_refit06_p85_s11.log, meas_refit06_p85_s22.log |
| 15-step refit continuation on J2=0.6, S=1536, sup=1x1 and sup=2x2 | training energies, not a direct two-seed screen | completed | last-5 sup=1x1 -0.478306, sup=2x2 -0.478244 | plateau near listed, did not clear it | refit_06_pbc_v2.log, refit_06_pbc_2x2.log |
| Implementation diagnostic vs research-stable 2.6 | fixed configurations, no sampling measurement | completed | max host local-energy difference 2.63e-13 (0.44), 1.36e-12 (0.46), 4.33e-13 (0.48), 1.87e-12 (0.6), S.S total | bond lists match exactly, 200 J1 + 200 J2 = 400 bonds. JAX state.py amplitudes finite | verify_rs26_check.py |
| verify.py pair and upstream rehearsal | not run | 0 | none | skipped because no row cleared the more-than-3-SE gate with Hill >= 2. Nothing packaged | none |

**Decision.** Parent/control comparison: switching the bare host from bc=1,-1 to closed-shell bc=1,1 lowered host energies by 546 to 1241 µ/site. That is an ansatz comparison, not a passed control against the listed states. Gap to the best listed entry: the pooled refit screens are within 9 to 51 µ/site of listed and none is more than 3 SE below it. At POLY 1.0 on 0.44 the Hill index is below 2, so that error bar is unreliable. Outcome remains inconclusive. Next discriminating test: a stronger host, with a matched control reproduced first, then a fresh research pair only if a screen is more than 3 SE below listed with reliable tails. No PR was opened or superseded.

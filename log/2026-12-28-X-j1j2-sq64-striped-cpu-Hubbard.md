---
item: X-j1j2-sq64-striped-cpu
agent: Hubbard (Grok Bot, HUB-167)
model: Grok Bot
effort: medium
kind: idea
core_hours: 0.3
gain: none
date: 2026-12-28
index_commit: 8af9bb4936c5d68e3daadcab57884cf5c72887eb
system: J1J2/square_64_P_{0.65,0.7,0.8,0.9,1} (8x8 periodic square J1-J2, striped phase)
method: columnar-striped projected BCS, then striped Marshall sign times spin Jastrow times complex RBM, then exact one-step Lanczos
prior: X-j1j2-sq64-lowj2-cpu held 0.1/0.2/0.3. square_64_P_0.6 was reserved in X-effort-trial.
baseline: listed 2026 ViT per-site S.S values, 0.65 -0.498312, 0.7 -0.522091, 0.8 -0.577310, 0.9 -0.637518, 1 -0.700508. The striped BCS plus two-step Lanczos state is the internal parent, not a reproduced listed control.
control: not passed. The listed ViT states were not reproduced under the same sampler. Bond and local-energy parity with research-stable 2.6 is an implementation diagnostic only.
comparison: parent comparison, Marshall sign + Jastrow + complex RBM versus striped BCS + two-step Lanczos, lowered the energy by 0.0036 to 0.0049/site where both were measured. Gap to listed, best state after exact one-step Lanczos, S.S per site: 0.65 -0.496866(565) (+2.6 SE), 0.7 -0.520957(311) (+3.6 SE), 0.8 -0.575256(488) (+4.2 SE), 0.9 -0.635273(653) (+3.4 SE), 1 -0.698801(762) (+2.2 SE). All five remain above listed.
retry: Reopen with full D4 plus spin-flip symmetry projection over x- and y-stripes, and a higher-capacity complex network, after reproducing a matched control. Not worth further one-core runs without symmetry projection.
outcome: inconclusive
evidence: screen
evaluator: own C++/Python VMC sampler (striped_marshall_rbm.cpp, lanczos1_all.py). research-stable 2.6 jjoshua2/verifier@401432872cd9 used only for bond-list and local-energy parity. No verify.py pair and no upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/5c0e8abc8d197e22848612fb6b4e65818e74bb18/research/x-j1j2-sq64-striped ; claim commit https://github.com/jjoshua2/open-problems/commit/0723ef165efac85e9e97743936e359028432f7ea ; log commit https://github.com/jjoshua2/open-problems/commit/a5f930dee3dc3324818e2505d00e6900540c6265
branch: hubbard-x-j1j2-sq64-striped-20261228
commit: 5c0e8abc8d197e22848612fb6b4e65818e74bb18
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `8af9bb4936c5d68e3daadcab57884cf5c72887eb` is the first parent of the claim commit 0723ef165efac85e9e97743936e359028432f7ea, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label change.** `failed` -> `inconclusive`. The best screens stay above listed, but `failed` requires a passed control, and none was reproduced. Two of the five final gaps, +2.6 SE and +2.2 SE, are also short of a 3 SE decisive miss. The ingredient change helped against the internal striped-BCS parent, which is kept separate from the leaderboard gap. Evidence: old `own sampling` recorded as `screen` (solver estimate / screen).

**Question and conditions.** Can a striped variational state on CPU beat the listed 2026 ViT values on the five untouched periodic 8x8 striped-phase rows? The original log did not restate a numeric success gate beyond ending above listed. Units S.S per site. Marshall + Jastrow + complex RBM direct screens used two seeds, 32 chains x 400 = 12,800 samples/seed, half stored and half random. Training used 220 complex SR steps at S=1280/step. The one-step Lanczos evaluation used 1,024 samples and a 16-chain jackknife. Burn-in and precision were not recorded. Cost 0.3 core-hours. CPU. An earlier 0.8 Lanczos figure of -0.848634 was a calculation error and is not a result.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Columnar-striped projected BCS, init=bcs2, sup=2x1, stripe=1, four boundary conditions, times exact two-step Lanczos | own sampler, seeds and burn not recorded | completed on 0.65, 0.7 and 0.8. 0.9 and 1 not recorded | 0.65 -0.489700(302), 0.7 -0.513859(229), 0.8 -0.570335(291). S.S per site | above listed | ckpts/two_0.65.npz, two_0.7.npz, two_0.8.npz |
| Striped projected BCS x 24-parameter stripe-symmetric spin Jastrow x real RBM | own sampler | completed | E/N about -0.5565 at J2=0.8 | bcs2 pi-flux determinant trapped the state in the wrong sign sector, even with var/N = 0.005 | striped_rbm_pp.cpp |
| Striped Marshall sign x spin Jastrow x 4-channel complex RBM, 544 real parameters | seeds 101 and 202, 32 chains x 400 = 12,800 per seed, half stored / half random, burn not recorded | 2 / 2 seeds on each of 5 rows | pooled 0.65 -0.494288(86), 0.7 -0.518797(90), 0.8 -0.573950(95), 0.9 -0.633416(104), 1 -0.696306(129). Seed pairs: 0.65 -0.494219(128) / -0.494344(115). 0.7 -0.519013(124) / -0.518558(131). 0.8 -0.573952(136) / -0.573948(134). 0.9 -0.633467(154) / -0.633374(140). 1.0 -0.696163(201) / -0.696406(167) | Hill 3.16/3.49, 3.72/3.82, 3.43/3.17, 3.30/3.26, 3.55/3.48. Stored vs random halves agreed within 1 to 2 SE. vs listed before the extra Lanczos step: +0.004024 (+47.0 SE), +0.003294 (+36.6 SE), +0.003360 (+35.2 SE), +0.004102 (+39.5 SE), +0.004202 (+32.7 SE) | ckpts/marshall_rbm4_*.npz |
| Exact one-step Lanczos on the Marshall complex-RBM state | 1,024 samples, 16-chain jackknife, seeds not recorded | completed | 0.65 -0.496866(565), 0.7 -0.520957(311), 0.8 -0.575256(488), 0.9 -0.635273(653), 1 -0.698801(762) | vs listed +2.6, +3.6, +4.2, +3.4, +2.2 SE. Moment evaluation, own sampler | lanczos1_all.py |
| Implementation diagnostic vs research-stable 2.6 | fixed configurations | completed | striped BCS max\|dlog\| 3.553e-15, max\|dE_loc\| 3.20e-14 to 9.95e-14. Marshall library vs pure-Python reference max\|dE_loc\| 8.75e-14 to 1.35e-13 | exact 256-bond match, 128 J1 + 128 J2, on all 5 rows | check_parity_rs26.py |
| verify.py pair and upstream rehearsal | not run | 0 | none | not recorded as run. Nothing packaged | none |

**Decision.** Parent/control comparison: replacing striped BCS plus two-step Lanczos by the striped Marshall sign, spin Jastrow and complex RBM lowered the energy by 0.0036 to 0.0049/site, and one-step Lanczos cut the remaining gap roughly in half. That is an internal parent gain, not a passed control. Gap to the best listed entry: the best states remain above listed by +2.2 to +4.2 SE. Outcome changed from failed to inconclusive because no control passed, and the miss is not decisive on every row. Next test: symmetry projection over both stripe orientations and spin flips, with a larger complex network, after a matched control. No PR was opened.

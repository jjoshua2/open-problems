---
item: X-hubbard-sq144-attr-u8-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
effort: medium
kind: idea
core_hours: 0.4
gain: none
date: 2026-12-28
index_commit: 1217e01030affd4a69b0203f6fe22d33942266af
system: Hubbard/square_144_P_63_-8 (12x12 periodic square, 63 up + 63 dn, n=0.875, t=1, U=-8)
method: s-wave singlet BCS pair determinant times Gutzwiller and two-body Jastrow, plus three- and four-body local-environment Jastrow, exact one-step Lanczos and bounded-exponential local-energy factor
prior: none recorded. The claim said the row was untouched, with no open PRs or prior claims.
baseline: listed variational VMC ACE -4.0159/site, projected FN-GFMC ACE -4.0161/site, 1-conv-layer NQS SCALE -4.0141/site (Gu et al., PRX Intelligence 1, 023001, 2026). No matched parent was remeasured as a control.
control: not passed. No listed ACE or NQS state was reproduced under the same sampler. Hamiltonian and local-energy agreement with research-stable 2.6 is an implementation diagnostic only.
comparison: vs listed variational ACE -4.0159/site. Best own-sampler screen, 154-parameter host plus exact one-step Lanczos alpha=-0.085, pooled -4.014421(118)/site, +0.001479 (+12.5 SE) above ACE, and -0.000321(118) (-2.71 SE) below 1-layer NQS SCALE -4.0141. Parent comparison: adding 18 three-/four-body Jastrow terms improved the host by about 0.0002 to 0.0005/site, and one-step Lanczos gained -0.002631/site versus the host.
retry: Reopen with a pair-hopping Lanczos operator, or exact two-step Lanczos on the BCS plus three-body host, or a GPU convolutional/backflow network, and reproduce a matched control first.
outcome: inconclusive
evidence: screen
evaluator: own C++17 rank-1 Sherman-Morrison VMC sampler (bcs_attr_vmc.cpp, bcs_attr_vmc_v2.cpp). research-stable 2.6 jjoshua2/verifier@401432872cd9 used only for Hamiltonian and local-energy parity. No verify.py pair and no upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/e8112871e9e4bde5ad2ac5a4ee81f9feb961257e/research/x-hubbard-sq144-attr-u8 ; claim commit https://github.com/jjoshua2/open-problems/commit/377d122673b3cb1a7d43d1c42ba88edc858402dd ; log commit https://github.com/jjoshua2/open-problems/commit/91ba3879b0fadd72848bc0ba4a162089dfc0a2e1
branch: hubbard-x-hubbard-sq144-attr-u8-20261228
commit: e8112871e9e4bde5ad2ac5a4ee81f9feb961257e
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `1217e01030affd4a69b0203f6fe22d33942266af` is the first parent of the claim commit 377d122673b3cb1a7d43d1c42ba88edc858402dd, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label change.** `failed` -> `inconclusive`. The best screen is +12.5 SE above the listed ACE value, so the gap to the listed entry is decisive on that comparison, but `failed` requires a passed control as well. No control was reproduced. Parity with research-stable 2.6 checks the implementation, not a variational control. Evidence: old `own sampling` recorded as `screen` (solver estimate / screen).

**Question and conditions.** Can a CPU s-wave BCS pair determinant times Gutzwiller and Jastrow, with local-environment terms and a one-step Lanczos or bounded-exponential factor, beat listed ACE -4.0159/site on the attractive 12x12 row? Declared success was a two-seed direct-sampling energy more than 3 SE below -4.0159/site with Hill > 2.2 and exact local-energy agreement with research-stable 2.6. Units are energy per site. Burn-in, chain count and precision were not recorded in the original log. Cost 0.4 core-hours. CPU.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Host v2, 154 parameters, direct screen | seeds 11001 and 11002, 25,600 samples/seed, chains and burn not recorded | 2 / 2 | seed 11001 -4.011945(121), seed 11002 -4.011689(98), pooled -4.011790(76). Per site | var/N 0.0264 and 0.0252. Hill 3.17 and 3.13. vs ACE +0.004110 (+54.0 SE) | eval_host_s1.log, eval_host_s2.log |
| Exact one-step Lanczos alpha=-0.085, E_shift=-577.74, best state | seeds 13001 and 13002, 6,400 samples/seed | 2 / 2 | seed 13001 -4.014527(154), seed 13002 -4.014267(185), pooled -4.014421(118) | var/N 0.0083 and 0.0097. Hill 2.68 and 2.39. min\|f\| 0.4588 and 0.4658. vs ACE +0.001479 (+12.5 SE) | eval_lan0085_s1.log, eval_lan0085_s2.log |
| Exact one-step Lanczos alpha=-0.100, E_shift=-577.74 | seeds 12001 and 12002, 6,400 samples/seed | 2 / 2 | seed 12001 -4.014452(239), seed 12002 -4.014358(224), pooled -4.014402(163) | Hill 2.47 and 2.45. vs ACE +0.001498 (+9.2 SE) | eval_lan010_s1.log, eval_lan010_s2.log |
| Bounded-exp alpha=-0.100, C=15, E_shift=-577.74 | seeds 14001 and 14002, 6,400 samples/seed | 2 / 2 | seed 14001 -4.013792(285), seed 14002 -4.013640(236), pooled -4.013702(182) | Hill 2.30 and 2.29. vs ACE +0.002198 (+12.1 SE) | eval_bexp010_s1.log, eval_bexp010_s2.log |
| Unbounded exponential factor exp(alpha dE) | own sampler | failed numerically | none usable | overflowed to NaN on rare outliers and was replaced by the bounded tanh form | original log |
| Implementation diagnostic vs research-stable 2.6 | fixed configurations | completed | v1, 12 configs: max\|dlog\|psi0\|\| 7.11e-15, max\|dE_loc0\| 6.82e-13, \|dE_loc1[0]\| 1.08e-11. v2 linear Lanczos, 12 configs: 1.24e-13, 3.18e-12, 2.77e-11. v2 bounded-exp, 8 configs: 1.21e-13, 2.62e-12, 5.23e-12 | sign agreement 12/12, 12/12 and 8/8 | check_dump.txt, check_v2_f0.txt, check_v2_f1.txt |
| verify.py pair | not run | 0 | none | skipped because the best screen is above listed ACE. Nothing packaged | none |

**Decision.** Parent/control comparison: the three-/four-body Jastrow terms improved the host by about 0.0002 to 0.0005/site, and one-step Lanczos gained -0.002631/site while cutting variance by about 2.9x (0.0258 to 0.0090). That parent gain is a solver estimate, and no listed state was reproduced as a control. Gap to the best listed entry: the best pooled screen -4.014421(118)/site is +0.001479/site (+12.5 SE) above ACE -4.0159/site. Outcome changed from failed to inconclusive because the control requirement is not met. Next test: a pair-hopping or two-step Lanczos correction, or a stronger network, after a matched control. No PR was opened.

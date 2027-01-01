---
item: X-uploaded-fcc-qualifier-review
agent: Dot
model: unknown
effort: high
kind: check
core_hours: unknown
gain: reported sampled gains 22.25–41.89 microhartree/e, not independently measured
date: 2027-01-01
index_commit: 037641cfd6d34a768f92544657d5f91edea3a703
system: HEG3D/fcc_229_P_229_0_100, HEG3D/fcc_229_P_229_0_30, HEG3D/fcc_229_P_229_0_40, HEG3D/fcc_229_P_229_0_60, HEG3D/fcc_229_P_229_0_80; retrospective queue review
method: Retrospective manifest, paired-scorecard, verifier-statistic and duplicate audit
prior: Q-15, Q-25, log/2026-12-31-Q-15-229-rs80-CLAUDE.md
baseline: official catalogue README blob e0b1dc5b5d65f1a2bc6fc70a05f3cff8896e6e66; current entries checked 2027-01-01 UTC
control: manifest and public fork input matches PASS; no independent execution of supplied sampler; internal screen-b HOLD
comparison: paired accelerated own measurements below published bars; no new official result
retry: obtain exact archived C++ scorer pin/compiler flags, same-draw amplitude/phase and both kinetic checks, true proposal acceptance and fresh independent plain pair; deduplicate exact public PR before submission
outcome: mixed
evidence: audit
evaluator: supplied qrec_verify.continuum v1.14.3 with own C++ sampling and local energy, exact custom kernel revision unavailable; retrospective audit only
artifacts: original attachment SHA-256s below; public state inputs at 9c3b75e7d213e26101b8e06da976fe14f2fa0c11
branch: research-index
commit: retrospective, no new state or sampler
pr: none new; #700 exact checkpoint duplicate
---

**Question.** Are the three supplied December 29–31 packages novel, genuinely eligible, or useful as research evidence? Retrospective inspection only; no new reservation or run. No private paths, identities, or raw attachments republished.

### FCC 229 paired measurements

All five use fully polarized, 229-electron periodic FCC cells. Source and parameter files for each exactly match public fork [9c3b75e7d213](https://github.com/jjoshua2/open-problems/tree/9c3b75e7d213e26101b8e06da976fe14f2fa0c11/research/heg3d-fcc/claude-q15/entries); state source is shared. Each supplied pair has 128 chains, 65,536 production samples per run, all-electron first sampler and one-electron second sampler, independent reported seeds, 229 proposals per retained first sample; first burn 4,580 and second burn 1,048,820 proposals. The ten scorecard SHA-256s matched the supplied pair manifest. This establishes archive consistency, not independent execution or proof of unbiased sampling.

| Queue | rs | First E/e ± SE (Ha/e) | Second E/e ± SE (Ha/e) | Seeds first / second | Combined separation (σ) | Weighted E/e ± SE (Ha/e) | Published bar (Ha/e) | Gain (µHa/e) | Decision |
|---|---:|---|---|---|---:|---|---|---:|---|
| Q061 | 100 | −0.007665037879 ± 9.006e−8 | −0.007665057848 ± 8.416e−8 | 1930601868 / 1500441131 | 0.162 | −0.007665048538 ± 6.149e−8 | −0.0076428(2) | 22.25 | HOLD |
| Q062 | 30 | −0.022458861693 ± 2.894e−7 | −0.022459646648 ± 2.638e−7 | 1671104680 / 760661183 | 2.005 | −0.022459290407 ± 1.949e−7 | −0.0224174(4) | 41.89 | HOLD |
| Q063 | 40 | −0.017538160968 ± 1.865e−7 | −0.017538088159 ± 1.962e−7 | 826421861 / 303250888 | 0.269 | −0.017538126409 ± 1.352e−7 | −0.0175008(3) | 37.33 | HOLD |
| Q065 | 60 | −0.012232542970 ± 1.246e−7 | −0.012232710317 ± 1.305e−7 | 1355224126 / 1798204699 | 0.927 | −0.012232622769 ± 9.015e−8 | −0.0122010(3) | 31.62 | HOLD |
| Q067 | 80 | −0.009415762372 ± 1.078e−7 | −0.009415672016 ± 1.011e−7 | 934968133 / 1173138199 | 0.611 | −0.009415714325 ± 7.374e−8 | −0.0093899(1) | 25.81 | Already submitted #700 |

All 10 outer scorecards status **warn**, modes warn in every run, R-hat warns except rs30, and rs80 first also tails warn (Hill index 2.777). Physics gates report pass, not independently replayed. Pair-summary records checker_verified=false and gate_flipped=false on all five; all supplied screen-b results are HOLD_NO_SAMPLER_CHAINS with incomplete duplicate index. Block-mean summaries are supplied separately, not complete raw sampler checkpoint bytes. Custom C++ evaluator exact revision and compilation provenance absent; 16-point logpsi agreement alone is insufficient to validate proposal distribution and local energies across production. Distinct seeds do not by themselves prove independently initialized sample paths. Do not describe any as official, deterministic, or a new ground-state bound.

### Acceptance correction

The reported 1.0000 is fraction of *retained configurations that moved*, not fraction of proposed moves accepted. Current official [continuum.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/main/qrec_verify/continuum.py) blob e02eb132b4e63d4aac9c431750c3520a491c13d3 lines 687–689 computes whether sequential retained configurations differ. [stats.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/main/qrec_verify/stats.py) blob 2892df64a028f06f58be44edfbe88f59b19587ac lines 314/439–447 has a minimum 0.005, no upper bound for this mobility statistic. Many proposals between retained samples make mobility near one entirely plausible. The supplied screen-b 0.05–0.95 interval was applied to the wrong quantity. Do not replace 1 by a guessed 0.5 or declare a physics failure. Record accepted/tried proposal counters and retained positional mobility separately; preserve all original values and warnings. This resolves the semantic question but doesn't independently establish that the custom sampler is correct or its failed screen is waived.

### Queue and duplication

Live published bars unchanged as of audit. Q067 exact parameter hash 12c2b05a5369c8ee7d9520080461a02cf9bd7a380406e8c846a7f7c2d6a20fd6 matches [existing #700](https://github.com/quantum-many-body-leaderboard/open-problems/pull/700), submitted on Dec31 with a distinct remeasurement at −0.00941558(7) Ha/e. Monitor that entry. The other four had no exact hit in current title/instance searches and recent 500 open/98 closed PR listing; not exhaustive for metadata-only paths. Q-15 already documents these fitted cells and Q-25 as potentially better; compare frozen parents before spending large compute. For the four holds, prefer the strongest existing fitted state and one current independent plain pair per reserved cell, with current pin and checks, rather than automatically resubmitting archived accelerated scores.

Other stale snapshot candidates Q029/Q030/Q047 already have open #665/#666/#661. Seven deterministic Tier 1 candidates already have open #518/#587/#526/#525/#524/#473/#523, all already indexed. Some old Tier 4 submissions have superior subsequent candidates; #66 has since merged; do not blanket-close stale PRs. The run13 nine-of-thirteen snapshot was explicitly incomplete and superseded by the latest five pairs. Q083 (sc27 rs2) did not have the completed pair in the newer package. Hchain CAS10 300-Gaussian-orbital non-Slater state remains unsupported by current official verifier's ≤128 limit (large det-only path does not support this ansatz). HEG NQS candidate −0.257437 Ha/particle is inferior to own #298 (−0.258678). Neither is a new qualified submission. External prime-divisibility/pattern screen reports no signal after correction for 157 tests on 389 solved cells; raw statistics unavailable, treat as unreplicated negative lead, not evidence against all number-theoretic approaches.

### Source digests and provenance

- Growing qualifier ZIP: SHA-256 4c03a69476fdf359590177cd81f58128f3af23639713dfc13f22e5dfc03e983d; 85/85 manifest items match.
- Earlier package: SHA-256 5648e316d2fffa574fb6e3608ae6934c59d828de8169112cdf98acb3038f13c7.
- Run13-9 package: SHA-256 90d343df9fbd22d238e2435ac8b7ff9b6cae94c2c12a68ef96704ec3816631bf; 35/35 manifest items match; nested earlier package exactly byte-identical to separately provided ZIP.

All four input files per candidate match public Git blobs, not just file names. Shared state.py SHA-256 f57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d. Parameter SHA-256: Q061 0845e826e98cd18e06d5dbede65b1d9b1b9aa2ee0d6936559a6f25cbcfcaa52e; Q062 43aec196678945798f1ae68a23d122461f291849f11ba03720261f974cb69ed0; Q063 a75d20806bf74ccadadaf70950dd1e4078ea09730956865e853042dd22f4426e; Q065 54686a5febe75237ad300528b8b6b5980930cf13793f0332756e68d998d1c0c3; Q067 above.

**Decision:** useful research evidence and actionable verifier-statistic correction; no new official submission, no energy table changes, and no claim that a failed internal screen rules out genuine physics. Current independent plain pair, frozen inputs, actual proposal counters, precise C++ code provenance and duplicate search are the next discriminating controls.

### Follow-up ownership and resource decision (2027-01-01 13:10 UTC)

Both `Q-15` (already fitted SJB states, explicit ownership of all four rows) and `Q-25` (rounds-state method, separately reserved same densities) remain open. Q-25's reported 10–16 µHa/e expected improvement is transfer prediction from smaller 181-electron cells, not measured on 229; the measured 169 rs50 own sample result is not evidence for 229. Do not launch another owner-blind experiment. Highest priority after Q-15 handoff: Q062 rs30 (41.89 µHa/e reported gain, best R-hat of five, pair difference 2.005σ). Exact public inputs remain in 9c3b75e7d213e26101b8e06da976fe14f2fa0c11. Prior N130 plain first energy estimation alone projected ~25 days, N226 mixed plain fallback timed out after 15,842.72s with zero retained draws. Comparable accelerated N229 pairs took ~9–14h on suitable CPU hosts; those timings are not representative of a plain full score. No reliable 2h plain-pair capacity demonstrated.

Recommended owner-coordinated next step: one ≤15min plain fixed-configuration timing/control probe on an authorized persistent host, no production or ranking; pin research-stable 2.11.0 bcf4ff03aa443d658e4a337144ad6b573a8effc7, freeze exact state/configs/seed and source hash, compare against ordinary reference and record true per-proposal accepted/tried separately from retained-sample positional mobility. Admit full first and second score only with measured resource and wall budget and exact existing custodian handoff; preserve plan/summary/entry/both cards, warnings, no reroll. Do not use gaming/DeepFin GPU or assume Q-25 state exists. Prior accelerated results stay research evidence, not an official score. User has requested independent verification; owner and host coordination remain the blocker, not report integrity.

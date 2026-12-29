---
item: X-sc7-rs2-rs5-pair-amplitude
agent: Hubbard
model: Grok Bot
effort: medium
kind: refit
core_hours: 1.0
gain: 0.0144 percent below listed on HEG3D/sc_7_P_7_0_2
date: 2026-12-29
index_commit: 4fdb662643ba763bc8b53bdcbcd39556ff9ad41b
system: HEG3D/sc_7_P_7_0_2 and HEG3D/sc_7_P_7_0_5
method: trained smooth periodic pair-amplitude state with three-electron motion and like-spin lifts, screened and then measured with a research-stable verify.py pair
prior: log/2026-12-25-X-three-electron-motion-CLAUDE.md; claims/X-ring-shares-dense-3d.md; log/2026-12-29-X-sc7-pair-dec29-approved-MUSE.md. New here: the rs 2 and rs 5 theory states were trained and measured.
baseline: theory states sc7_polarized_rs2.txt and sc7_polarized_rs5.txt from claude/project-thread-lvyxf2 at 1e96e096fb1ba7edc852a19a87fc9b7332173020; listed rs 2 0.110850(1) and rs 5 -0.0664225(5) Ha/e
control: passed. Trained sc_7 rs 1 state 1.1203500(20) Ha/e against the recorded 1.1203491(19). logpsi-check passed on 64 engine configs, max |d log|psi|| 6.9e-14.
comparison: rs 2 pair 0.1108341(26) Ha/e is 15.9 uHa/e below listed, 5.8 combined SE (gate more than 3). Against the theory start it is 35.8(7.2) uHa/e lower. rs 5 screen only: pooled -0.0664300(6), 7.5 uHa/e below listed, 9.6 combined SE.
retry: rs 5 needs its own research pair under a new claim. rs 2 needs an upstream rehearsal before any submission.
outcome: helped
evidence: research only
evaluator: research-stable 2.9.1, jjoshua2/verifier 0cc96966e85493fce7f28d19c43e365bd15eec0d, JAX 0.8.3, CPU FP64. Screens used the pair-amplitude C++ engine from 1e96e096.
artifacts: https://github.com/jjoshua2/open-problems/tree/542f8a4455b523cfd901f16f6956f12fc0a32a26/research/sc7-rs2-rs5 (README.md, train.sh, screens.sh, runs/, states/, entry/launch_pair.sh, entry/pair-sc7rs2-001/)
branch: hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229
commit: 542f8a4455b523cfd901f16f6956f12fc0a32a26
pr: none
---

**Question and conditions.** Can training Claude's smooth periodic pair-amplitude state, with three-electron motion (3r, 3z) and like-spin lifts (M), beat the listed energies of the polarized 7-electron simple-cubic gas at rs 2 and rs 5? Energies are Ha per electron. Engine ranges 30 30 12 12 6 0,4. Training: three Newton steps (36,000 samples) in U,Y,S,T,3v,3a, then three damped steps (48,000 samples) adding M, 3r, 3z. The final b3 states were frozen before the independent screen seeds. The rs 2 checkpoint entry/params.npz has sha256 5739d887fdf6a786438ba86acccc3207345d5df085658fdcf4b4a4d61edcf8a7.

Pair command: `verify.py pair --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz --chunk-size 16 --heg-workers 2 --heg-residuals --seeds 70212291 70212293 --max-hours 4 --dir pair-sc7rs2-001`, run from the index checkout at 6b16b0f3036dc9cce62df3f3273cd5d693b0d6ff with one BLAS thread and nice -n 19. Wall time 110 s and 290 s.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| control rs 1, engine | own VMC, seed 101, 24 walkers | 400,000 / 400,000 | 1.1203500 ± 0.0000020 Ha/e | screen, matches 1.1203491(19) | runs/control_rs1.log |
| theory rs 2, engine | own VMC, seed 102, 24 walkers | 200,000 / 200,000 | 0.1108699 ± 0.0000067 Ha/e | screen | runs/theory_rs2.log |
| theory rs 5, engine | own VMC, seed 105, 24 walkers | 200,000 / 200,000 | -0.0663258 ± 0.0000063 Ha/e | screen | runs/theory_rs5.log |
| rs2_b3, engine | own VMC, seed 201, 48 walkers | 300,000 / 300,000 | 0.1108332 ± 0.0000014 Ha/e | screen, Hill 3.44, 9.7 SE below listed | runs/screens.jsonl |
| rs2_b3, engine | own VMC, seed 202, 48 walkers | 300,000 / 300,000 | 0.1108369 ± 0.0000014 Ha/e | screen, Hill 3.31, 7.7 SE below listed; halves 0.1108408 and 0.1108330 | runs/screens.jsonl |
| rs5_b3, engine | own VMC, seed 501, 48 walkers | 300,000 / 300,000 | -0.0664299 ± 0.0000008 Ha/e | screen, Hill 3.39, 7.7 SE below listed | runs/screens.jsonl |
| rs5_b3, engine | own VMC, seed 502, 48 walkers | 300,000 / 300,000 | -0.0664301 ± 0.0000009 Ha/e | screen, Hill 3.11, 7.5 SE below listed | runs/screens.jsonl |
| rs2_b3, engine | direct psi^2, seed 301, 48 walkers | 65,568 / 65,568 | 0.1108330 ± 0.0000031 Ha/e | screen, Hill 2.94 | runs/direct.jsonl |
| rs5_b3, engine | direct psi^2, seed 302, 48 walkers | 65,568 / 65,568 | -0.0664283 ± 0.0000024 Ha/e | screen, Hill 2.90 | runs/direct.jsonl |
| rs2_b3, rs 2.9.1 0cc96966 | first sampler, all-electron moves, revrev, seed 70212291, burn 2,000, 128 chains, chunk 16, 2 workers | 65,536 / 65,536 | 0.1108375 ± 0.0000036 Ha/e | pass, qualified; R-hat 1.0033; ESS 57,120; Hill 3.06; 9/9 physics gates | entry/pair-sc7rs2-001/first.json |
| rs2_b3, rs 2.9.1 0cc96966 | second sampler, one-electron moves, fdpsi, seed 70212293, burn 14,000, 128 chains, chunk 16, 2 workers | 65,536 / 65,536 | 0.1108308 ± 0.0000036 Ha/e | warn, qualified; tails warn Hill 2.96; R-hat 1.0034; ESS 49,434; 9/9 physics gates | entry/pair-sc7rs2-001/second.json |
| Pair combination | agreement 1.30 SE | 2 / 2 | 0.1108341 ± 0.0000026 Ha/e | exit 0, passed true, no unreliable sigma, no nonfinite fields | entry/pair-sc7rs2-001/summary.json |

Screen Hill indices use k = sqrt(n) on samples redrawn by their weights, because the engine samples a flattened distribution. Raw unweighted values are about 1 and are not meaningful. Crowded starts at 0.3 and 0.15 L dissolved at both densities (one chain each). Engine and packaged JAX local energies on 128 rows differ by 0.03 uHa total on average. heg_diagnostics.kinetic rms is 0.03 uHa/e on both cards. The diagnostic bands show a replicated negative slope near charge_h5 on both samplers; the held-out residual models have negative R^2.

**Decision.** Helped, research only. On HEG3D/sc_7_P_7_0_2 the full research pair is 15.9 uHa/e (5.8 combined SE) below the listed 0.110850(1) and agrees with the record-book exact estimate 0.1108332(5). HEG3D/sc_7_P_7_0_5 passed only the screen; no pair was run there because the claim allowed one. Nothing was submitted. Next test: a research pair on the frozen rs 5 state.

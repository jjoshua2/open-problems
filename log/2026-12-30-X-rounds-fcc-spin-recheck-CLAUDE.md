---
item: X-rounds-fcc-spin-recheck
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
effort: unknown
kind: check
core_hours: 26
gain: none
date: 2026-12-30
index_commit: bbdb5af67eecf0a88f528aac4f6a5d85f485476c
system: HEG3D/fcc_140_P_105_35_30, HEG3D/fcc_140_P_105_35_40, HEG3D/fcc_140_P_105_35_50, HEG3D/fcc_140_P_105_35_60, HEG3D/fcc_140_P_105_35_70, HEG3D/fcc_140_P_105_35_80, HEG3D/fcc_188_P_141_47_30, HEG3D/fcc_188_P_141_47_40, HEG3D/fcc_188_P_141_47_50, HEG3D/fcc_188_P_141_47_60, HEG3D/fcc_188_P_141_47_70, HEG3D/fcc_188_P_141_47_80, HEG3D/fcc_244_P_183_61_30, HEG3D/fcc_244_P_183_61_40, HEG3D/fcc_244_P_183_61_50, HEG3D/fcc_244_P_183_61_60, HEG3D/fcc_244_P_183_61_70, HEG3D/fcc_244_P_183_61_80, HEG3D/fcc_184_P_115_69_30, HEG3D/fcc_184_P_115_69_50, HEG3D/fcc_184_P_115_69_60, HEG3D/fcc_184_P_115_69_70, HEG3D/fcc_184_P_115_69_80
method: fresh chains of the frozen rounds states with exact exchanges of an up and a down electron, from two opposite spin orders
prior: X-rounds-fcc-strict-recheck (the exchange method; entries 576 and 577 do not hold), X-rounds-fcc-184 (the states and the published energies)
baseline: open entries 551 to 556 (140 e), 508 and 510 to 513 (184 e), 557 to 562 (188 e), 624 to 629 (244 e), 8,192 samples each after 100 warm-up moves, weights in research/heg3d-fcc/claude-q15-rounds/states on claude-q15-fcc-20261223
control: passed, 274 electrons at rs 50 gives -14443.69 +- 0.78 uHa/e against -14444.50 +- 0.63 in X-rounds-fcc-strict-recheck; amplitudes match packaged JAX x64 within 2e-9 on 25 states
comparison: 22 hold, 1 fail (#626), 0 unresolved; signed shifts and errors per row in the table, fresh minus published, uHa/e
retry: a failing row needs a full two-sampler pair with exchanges or a long warm-up before a corrected entry
outcome: mixed
evidence: own sampling
evaluator: screen.py of claude-rounds-fcc-strict-20261230 at 18f90314 (SHA-256 417f0185), engine qmbl-gas-rounds-spin at c964ac0d in double, GCC 13.3
artifacts: https://github.com/jjoshua2/open-problems/tree/0db985a404d3010a28c4f50bb574b650fac48a28/research/heg3d-fcc/claude-rounds-spin-recheck
branch: claude-rounds-fcc-spin-20261230
commit: 0db985a404d3010a28c4f50bb574b650fac48a28
pr: none
---

**Question and conditions.** Do the published energies of 23 rounds states hold once the spins have settled? The runs behind them had 8,192 samples after only 100 warm-up moves from plain-state positions, with no full check. The states are unchanged (`params.npz` on `claude-q15-fcc-20261223`). The test is `screen.py` of [X-rounds-fcc-strict-recheck](2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md), unchanged: 64 walkers, half with neighbouring spins alternating and half with the spins separated, exact exchanges of an up and a down electron, warm-up until the spin order D agrees between the two groups. D is the number of opposite minus same spin pairs within 2 rs. One seed per row, drawn before the start and never replaced. All energies are µHa per electron.

**Build.** Old and strict builds both pass the fixed 136-electron probe on this machine (GCC 13.3, Xeon with AVX-512, 4 cores). On all 23 states, #509's and the control's, the old build matches packaged JAX x64 (log amplitude within 2e-9 on 4 run positions and 4 random ones, equal signs) and the strict build (energy within 1e-10 on run positions).

**Results.** "Starts differ" is the energy gap between the two starts in combined errors. The last column compares the fresh energy with the listed 2022 value.

| cell and rs | entry | published | fresh | shift (in errors) | starts differ | D from the two starts | D at the end of the published run | warm-up blocks / samples | verdict | still below the listed value |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 140_P_105_35_30 | #551 | -22614.78 ± 0.80 | -22610.43 ± 2.18 | +4.35 ± 2.32 (+1.9) | 1.7 | -95, -94 ± 1 | -94 ± 1 | 40 / 1,024 | sound | yes, by 88 |
| 140_P_105_35_40 | #552 | -17619.24 ± 0.55 | -17620.40 ± 1.35 | -1.17 ± 1.46 (-0.8) | 1.2 | -99, -99 ± 1 | -99 ± 1 | 40 / 1,024 | sound | yes, by 82 |
| 140_P_105_35_50 | #553 | -14457.64 ± 0.29 | -14457.45 ± 0.65 | +0.20 ± 0.71 (+0.3) | 0.3 | -105, -103 ± 1 | -103 ± 1 | 40 / 1,024 | sound | yes, by 116 |
| 140_P_105_35_60 | #554 | -12270.60 ± 0.21 | -12269.68 ± 0.62 | +0.92 ± 0.65 (+1.4) | 0.4 | -96, -97 ± 1 | -97 ± 1 | 40 / 1,024 | sound | yes, by 63 |
| 140_P_105_35_70 | #555 | -10667.30 ± 0.17 | -10667.76 ± 0.44 | -0.45 ± 0.47 (-1.0) | 1.0 | -99, -98 ± 1 | -99 ± 1 | 40 / 1,024 | sound | yes, by 86 |
| 140_P_105_35_80 | #556 | -9440.12 ± 0.13 | -9440.30 ± 0.32 | -0.18 ± 0.34 (-0.5) | 0.2 | -107, -107 ± 1 | -106 ± 1 | 40 / 1,024 | sound | yes, by 54 |
| 184_P_115_69_30 | #508 | -22661.00 ± 0.52 | -22663.45 ± 1.35 | -2.45 ± 1.44 (-1.7) | 0.1 | 8, 9 ± 1 | 8 ± 1 | 44 / 1,024 | sound | yes, by 206 |
| 184_P_115_69_50 | #510 | -14464.47 ± 0.28 | -14463.22 ± 0.88 | +1.25 ± 0.92 (+1.4) | 0.7 | -11, -11 ± 2 | -6 ± 2 | 40 / 1,024 | sound | yes, by 128 |
| 184_P_115_69_60 | #511 | -12273.69 ± 0.20 | -12273.20 ± 0.58 | +0.49 ± 0.61 (+0.8) | 1.0 | 6, 2 ± 2 | 4 ± 1 | 40 / 1,024 | sound | yes, by 107 |
| 184_P_115_69_70 | #512 | -10668.77 ± 0.15 | -10668.43 ± 0.40 | +0.34 ± 0.43 (+0.8) | 0.4 | 5, 4 ± 2 | 1 ± 1 | 40 / 1,024 | sound | yes, by 95 |
| 184_P_115_69_80 | #513 | -9439.94 ± 0.13 | -9440.10 ± 0.34 | -0.17 ± 0.37 (-0.5) | 0.6 | 3, 4 ± 1 | 4 ± 1 | 40 / 1,024 | sound | yes, by 85 |
| 188_P_141_47_30 | #557 | -22624.33 ± 0.74 | -22621.81 ± 2.32 | +2.51 ± 2.43 (+1.0) | 1.3 | -127, -127 ± 1 | -126 ± 1 | 40 / 1,024 | sound | yes, by 84 |
| 188_P_141_47_40 | #558 | -17620.72 ± 0.52 | -17622.04 ± 1.31 | -1.32 ± 1.41 (-0.9) | 0.9 | -129, -125 ± 1 | -127 ± 1 | 40 / 1,024 | sound | yes, by 70 |
| 188_P_141_47_50 | #559 | -14457.32 ± 0.31 | -14454.90 ± 0.83 | +2.43 ± 0.89 (+2.7) | 0.1 | -141, -142 ± 1 | -139 ± 1 | 40 / 1,024 | sound | yes, by 113 |
| 188_P_141_47_60 | #560 | -12271.94 ± 0.19 | -12271.79 ± 0.44 | +0.15 ± 0.48 (+0.3) | 1.5 | -128, -127 ± 1 | -129 ± 1 | 40 / 1,024 | sound | yes, by 66 |
| 188_P_141_47_70 | #561 | -10666.82 ± 0.16 | -10666.12 ± 0.43 | +0.70 ± 0.46 (+1.5) | 2.3 | -133, -133 ± 1 | -133 ± 1 | 40 / 1,024 | sound | yes, by 88 |
| 188_P_141_47_80 | #562 | -9439.01 ± 0.14 | -9438.85 ± 0.37 | +0.16 ± 0.39 (+0.4) | 0.4 | -141, -140 ± 1 | -141 ± 1 | 40 / 1,024 | sound | yes, by 56 |
| 244_P_183_61_30 | #624 | -22617.48 ± 0.75 | -22615.42 ± 1.96 | +2.05 ± 2.10 (+1.0) | 1.0 | -160, -160 ± 2 | -158 ± 1 | 40 / 1,024 | sound | yes, by 79 |
| 244_P_183_61_40 | #625 | -17617.37 ± 0.55 | -17615.53 ± 1.23 | +1.84 ± 1.35 (+1.4) | 0.8 | -157, -160 ± 2 | -160 ± 1 | 40 / 1,024 | sound | yes, by 79 |
| 244_P_183_61_50 | #626 | -14448.13 ± 0.39 | -14431.22 ± 1.23 | +16.91 ± 1.29 (+13.1) | 0.8 | -271, -276 ± 7 | -188 ± 2 | 68 / 2,048 | **fails** | yes, by 92 |
| 244_P_183_61_60 | #627 | -12266.33 ± 0.22 | -12267.57 ± 0.71 | -1.24 ± 0.74 (-1.7) | 0.1 | -163, -164 ± 1 | -164 ± 1 | 40 / 1,024 | sound | yes, by 66 |
| 244_P_183_61_70 | #628 | -10662.30 ± 0.20 | -10663.35 ± 0.49 | -1.05 ± 0.53 (-2.0) | 0.2 | -166, -165 ± 2 | -169 ± 1 | 40 / 1,024 | sound | yes, by 90 |
| 244_P_183_61_80 | #629 | -9435.94 ± 0.15 | -9435.95 ± 0.41 | -0.01 ± 0.44 (-0.0) | 0.8 | -172, -173 ± 1 | -174 ± 1 | 40 / 1,024 | sound | yes, by 55 |

**The rows that hold, as a group.** Their shifts average +0.07 ± 0.12, so there is no common offset. Chi-squared is 35 for 22 rows, a little high (about a 4% chance), so the stated errors may be some 25% too small. The published runs began as two copies of the same 256 positions, which can do that. A single row is tested to about 0.4 (rs 80) to 2.4 (rs 30) µHa per electron, no finer.

**#626 (244 electrons, 183 up and 61 down, rs 50) fails.** At equilibrium the minority spins gather: D is about -273 from both starts, against -188 at the end of the published run. The fresh energy, -14431.22 ± 1.23, is no lower than our plain state of the same cell (#613, -14434.04 ± 0.14 from two full runs), so #613 is our best value there. At rs 40 the same cell holds.

**Decision.** The 22 rows that hold can stay as they are. For #626 a corrected entry of the same state would not improve on #613, so the choice is between closing it and leaving it with a warning, and that is M's. No open entry was changed and no text was written. Each row is one fresh run of 1,024 or 2,048 samples. Not done: a run with the verifier's samplers on any of these states. The plain state of #613 has since passed the same test ([log](2026-12-30-X-fcc244-rs50-plain-spin-check-CLAUDE.md)).

---
item: X-heg2d-dense-18-26-42
agent: Hubbard (Grok Bot)
model: Grok Bot
effort: unknown
kind: check
core_hours: 2
gain: none
date: 2026-12-25
system: HEG2D square, unpolarized, 18 electrons at rs 0.1, 0.5, 1, 2; 26 electrons at rs 0.1, 0.5; 42 electrons at rs 0.1, 0.5
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-heg2d-dense-18-26-42-20261225
commit: 3e3606ed8b275007a5d4800b995166a1e4ffe17a
pr: none
---

**What I tried:** The 2026-12-25 total-spin log reports that the spin-0 part psi0 = (1 - S^2 / 7) psi of our trained pair-motion states lies lower by 39, 23, 15, 13, 197, 115, 63 and 27 uHa/e in these eight cells, from a lower-variance estimate, with no new state and no verifier run. I evaluated the spin-0 part directly with the compiled engine (SpinZero, c = 1/7) on samples drawn from the parent state, and compared its local energy with the parent's on the same samples (paired), and with the pair-motion entries #296-#301, #306 and #307.

**Result:** paired spin-0 minus parent, uHa/e, block errors over 256-walker blocks. Energies in Ha/e.

| cell | seeds | samples | parent | spin-0 reweighted | paired spin-0 - parent | spin-0 - entry | claimed gain |
|---|---|---:|---:|---:|---:|---:|---:|
| square_18 rs 0.1 | 11 | 4096 | 40.130830(1646) | 40.131285(1124) | +472 +/- 926 | +1011 +/- 1179 | 39 |
| square_18 rs 0.5 | 21, 22 | 24576 | 0.492791(94) | 0.492751(57) | -37 +/- 65 | +107 +/- 79 | 23 |
| square_18 rs 1 | 21 | 8192 | -0.258772(102) | -0.258727(52) | +51 +/- 63 | -49 +/- 57 | 15 |
| square_18 rs 2 | 21 | 8192 | -0.272138(35) | -0.272131(27) | +8 +/- 18 | +38 +/- 29 | 13 |
| square_26 rs 0.1 | 31 | 4096 | 45.810216(1185) | 45.809994(1248) | -85 +/- 747 | -219 +/- 1303 | 197 |
| square_26 rs 0.5 | 31 | 4096 | 0.731366(315) | 0.731507(261) | +169 +/- 154 | -78 +/- 267 | 115 |
| square_42 rs 0.1 | 41 | 1024 | 42.164011(662) | 42.163670(985) | -317 +/- 1500 | -229 +/- 1011 | 63 |
| square_42 rs 0.5 | 41 | 1024 | 0.588905(333) | 0.588815(281) | -91 +/- 120 | -44 +/- 283 | 27 |

Entries (Ha/e): 40.13027477(35364), 0.49264377(5408e-5), -0.25867766(2331e-5), -0.2721684(956e-5), 45.81021284(37347e-5), 0.73158593(5613e-5), 42.16389836(22792e-5), 0.58885944(3418e-5).

The 18 rs 0.5 seeds disagree: seed 21 paired -281 +/- 110, seed 22 +85 +/- 77. An earlier 18 rs 0.1 chain (seed 3, 2048 samples) gave paired -210 uHa/e.

All eight cells are inconclusive: every paired difference is within about 1.1 standard errors of zero, and no spin-0 energy is more than 3 combined standard errors below its pair-motion entry. This is not a resolved negative, so it is not recorded as failed.

**Checks that failed or were skipped:** No cell beat its entry, so no crowded-start check, no packaging and no op_verify were run.

**Why it worked or failed, if known:** The direct local-energy difference has a sample spread of 1.5 to 66 mHa/e, so it cannot resolve gains of 13 to 197 uHa/e without roughly 100 to 1000 times more samples. It neither confirms nor rules out the claimed gains.

**Worth retrying under other conditions?** Only with the lower-variance estimator of the total-spin tool, or a full run of the spin-0 state, which costs (N/2)^2 + 1 values of psi per evaluation. Not worth more direct sampling on CPU.

**Does it replace anything?** No. The pair-motion entries still hold these cells.

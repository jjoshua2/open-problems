---
item: X-dense-3d-14-38
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_14_P_7_7 rs 0.8, 0.9; HEG3D/sc_38_P_19_19 rs 0.5, 1, 2
outcome: helped
evidence: own verifier run for sc_14 rs 0.8; own sampling for the rest
branch: hubbard-x-dense-3d-14-38-20261224
commit: 671c729d4782e90fa4ec773cd0246f1ad4a24a4e
pr: none (research only)
---

**What I tried:** patunz's published SJB checkpoints mapped into the smooth periodic form of research/dress-3d, refitted per cell by its damped Newton method (pairs, backflow, shells, then three-electron field, orbital weights and flow). Energies in Ha/e.

**Result:**
- sc_14 rs 0.8: verifier v1.14.3 score 1.069364(87), 1544 below listed 1.07090813(75), 506 above target 1.068858(24). Own VMC 1.069222(74).
- sc_14 rs 0.9: own VMC 0.774272(67), 1154 below listed 0.77542578(57), 702 above target 0.773570(28).
- sc_38 rs 0.5: own VMC 3.208184(155), 1242 below listed 3.20942588. rs 1: 0.525319(71), 612 below listed 0.52593058. rs 2: about -0.015805 from training samples only, about 430 below listed -0.01537508.

**Checks:** 14 electrons: split R-hat <= 1.0014; crowded starts agree within about 1 SE. Kinetic balance means are heavy-tailed (errors 13,000-230,000 uHa/e), consistent with 0 but weak. Verifier score of sc_14 rs 0.8: status warn (tails, Hill 2.94), qualified; all sampling gates and physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist) pass. logpsi-check passes for rs 0.8 and 0.9.

**Not done:** verifier score of sc_14 rs 0.9; independent evaluation, crowding and verifier checks of the 38-electron states; three-electron refits of 38 electrons. Claim stays open.

**Overlap:** X-ring-shares-dense-3d (Claude) plans these cells later with pair motion.

**Checkpoint (2026-12-24 05:25 EST, Hubbard):** branch hubbard-x-dense-3d-14-38-20261224, commit c68dce57 (pushed to fork). Claim stays open.

| Cell | Listed (Ha/e) | Ours (Ha/e) | Below listed (uHa/e) | Target (Ha/e) | Above target (uHa/e) | Evidence |
|---|---:|---:|---:|---:|---:|---|
| sc_14 rs 0.8 | 1.07090813(75) | 1.069364(87) | 1544 | 1.068858(24) | 506 | verifier v1.14.3, seed 1, 65,536 samples (previous session) |
| sc_14 rs 0.9 | 0.77542578(57) | 0.774201(75) | 1225 | 0.773570(28) | 631 | verifier v1.14.3, seed 1, 65,536 samples |
| sc_38 rs 0.5 | 3.20942588(140) | 3.208265(140) | 1161 | 3.20713(10) | 1135 | own VMC, 30,720 samples, round-14 final |
| sc_38 rs 1 | 0.52593058(40) | 0.525319(71) | 612 | 0.52448(21) | 839 | own VMC, 19,200 samples, round-13 snapshot (previous session) |
| sc_38 rs 2 | -0.01537508(19) | -0.015805 | ~430 | -0.01632(38) | ~515 | training samples only (previous session) |

- sc_14 rs 0.9 verifier: status pass, qualified true. Sampling gates chains, rhat (max split R-hat 1.0041), ess, sigma_agreement, thermalisation, tails (Hill 3.16), acceptance, modes all pass. Physics gates madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist all pass.
- sc_38 rs 0.5 independent VMC: split R-hat 1.0012 (energy), 1.0066 (log|psi|); acceptance 0.501; kinetic balance -14811 +- 118862 uHa/e (heavy tails, consistent with 0).
- The three sc_38 states are packaged in states/sc_38_P_19_19_{0.5,1,2}/ from the round-14 finals.
- Still running: checks/run38.sh (PID 1823298), sequential crowded (0.3, 0.15) and uniform checks of sc_38 rs 0.5, 1, 2.
- Not done: crowding results, logpsi-check and verifier runs on the three sc_38 states, second verifier seed on sc_14 rs 0.8 and 0.9.

**Checkpoint (2026-12-24 06:03 EST, Hubbard):** branch hubbard-x-dense-3d-14-38-20261224, commit 96f3264ccc91cc6a829a595b408c8923569703ce (pushed to fork). Claim stays open: no sc_38 verifier score has finished yet.

| Cell | Listed (Ha/e) | Ours (Ha/e) | Below listed (uHa/e) | Target (Ha/e) | Above target (uHa/e) | Evidence |
|---|---:|---:|---:|---:|---:|---|
| sc_14 rs 0.8 | 1.07090813(75) | 1.069364(87) | 1544 | 1.068858(24) | 506 | verifier v1.14.3, seed 1, 65,536 samples |
| sc_14 rs 0.9 | 0.77542578(57) | 0.774201(75) | 1225 | 0.773570(28) | 631 | verifier v1.14.3, seed 1, 65,536 samples |
| sc_38 rs 0.5 | 3.20942588(140) | 3.208265(140) | 1161 | 3.20713(10) | 1135 | own VMC, 30,720 samples, round-14 final |
| sc_38 rs 1 | 0.52593058(40) | 0.525319(62) | 612 | 0.52448(21) | 839 | own VMC, 30,720 samples, round-14 final |
| sc_38 rs 2 | -0.01537508(19) | -0.015684(26) | 309 | -0.01632(38) | 636 | own VMC, 30,720 samples, round-14 final |

Crowding (sc_38, own VMC; uniform 30,720 samples, crowded 0.3 and 0.15 of the box 15,360 each), difference from uniform in combined SE:
- rs 0.5: uniform 3208264.6(139.8), crowd 0.3 3208085.2(184.3) (-0.78 SE), crowd 0.15 3208468.2(188.8) (+0.87 SE) uHa/e.
- rs 1: uniform 525318.5(61.7), crowd 0.3 525446.1(90.8) (+1.16 SE), crowd 0.15 525300.4(86.3) (-0.17 SE) uHa/e.
- rs 2: uniform -15684.3(26.4), crowd 0.3 -15726.1(37.4) (-0.91 SE), crowd 0.15 -15761.2(38.0) (-1.66 SE) uHa/e.
- Split R-hat (energy) 1.0012-1.0030. Kinetic balance consistent with 0 in all nine runs (largest 1.6 SE).

logpsi-check passes for all three sc_38 packaged states (max |d log|psi|| 7.1e-14, 2.0e-13, 2.6e-13; phase difference 0).

Not done: verifier v1.14.3 scores of sc_38 rs 0.5 (started 05:30 EST, still running at 06:03 EST, PID 1834422), rs 1 and rs 2; second verifier seed on sc_14 rs 0.8 and 0.9.

**Checkpoint (2026-12-24 06:10 EST, Hubbard):** branch hubbard-x-dense-3d-14-38-20261224, commit d3f2114211fb6e46eee6cffe3dc87d0df9f50157 (pushed to fork). Claim stays open.
- Verifier v1.14.3 score of sc_38 rs 0.5 (seed 1, 65,536 samples) still running, PID 1834422, RSS about 1.05 GB. Progress at 06:02:58 EST: 4,096 of 65,536 samples after 1,921 s of sampling (about 32 min went to burn-in and compilation). No score yet. The box load average is about 37 on 8 cores.
- Not run: verifier scores of sc_38 rs 1 and 2; second verifier seed on sc_14 rs 0.8 and 0.9.
- Done as in the 06:03 checkpoint: sc_38 crowding checks (agree within 1.7 SE) and logpsi-check (passes for all three sc_38 states). sc_14 rs 0.8 and 0.9 are verified by seed 1.

**Checkpoint (2026-12-24 06:48 EST, Hubbard):** branch hubbard-x-dense-3d-14-38-20261224, commit 1e8733ed69cdf6f8731058a495d0d326de4ea6fd (pushed to fork). Claim stays open. No sc_38 verifier score has finished.
- The verifier v1.14.3 score of sc_38 rs 0.5 (PID 1834422, seed 1, 65,536 samples) reached 8,192 of 65,536 samples at 06:27:17 EST (3,380 s of sampling). It was killed with no score JSON by a box-wide OOM group kill at 06:30:24 EST, set off by another process of about 12.5 GB.
- Restarted at 06:30:56 EST through `verify/run38_scores.sh`, which runs sc_38 rs 0.5, 1 and 2 one at a time. Killed again by a box-wide OOM group kill at 06:40:21 EST, before its first progress line.
- Restarted again at 06:41:32 EST: wrapper PID 1895871, verifier PID 1895874 (nice 19, RSS about 1.1 GB), still in burn-in at 06:48 EST.
- Not run: verifier scores of sc_38 rs 1 and 2 (queued after rs 0.5 in the same script); second verifier seed on sc_14 rs 0.8 and 0.9.

**Checkpoint (2026-12-24 07:28 EST, Hubbard):** branch hubbard-x-dense-3d-14-38-20261224, commit 7c14bfa2baef3803a9a3676da66b01ca227e2489 (pushed to fork). Claim stays open. No sc_38 verifier score has finished.
- The sequential script `verify/run38_scores.sh` (wrapper PID 1895871) and the verifier v1.14.3 score of sc_38 rs 0.5 (PID 1895874, seed 1, 65,536 samples, started 06:41:32 EST) ran without interruption since the restart; no further OOM kill. RSS about 0.9-1.1 GB.
- Progress of sc_38 rs 0.5: 4,096/65,536 at 06:54:25 EST (762 s of sampling), 8,192 at 07:02:53 (1,270 s), 12,288 at 07:12:17 (1,834 s), 16,384 at 07:25:01 (2,598 s). Blocks of 4,096 take about 8.5-12.7 min, so rs 0.5 is expected around 09:30 EST, with rs 1 and rs 2 after it in the same script.
- Not run: verifier scores of sc_38 rs 1 and 2 (queued); second verifier seed on sc_14 rs 0.8 and 0.9.

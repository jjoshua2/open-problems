---
item: X-sc54-mid-pair-motion
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_54_P_27_27 at rs 5, 10, 20 (3D unpolarized simple-cubic cell, 54 electrons)
outcome: failed
evidence: own sampling
branch: hubbard-x-sc54-mid-pair-motion-20261224
commit: e365f82ae383315509f73315aa3c5d443b272872
pr: none
---

**What I tried:** Claude's zero-parameter pair-motion theory states (`derive.py sc 27 27 <rs>`, copied read-only from `fork/claude/project-thread-lvyxf2` bb432ce7) for the untouched intermediate-density rows, with engine ranges `74 74 12 12 7 4`. derive.py reports `stars 74 12`; the state files hold U, Y stars 0..73, S, T 0..11, three-electron stars 0..5. Range check on 40 random positions: ranges 59, 74, 90 and 120 give the same ln|psi| (< 1e-12), so nothing is truncated; 24 24 6 6 3 4 truncates. Then JAX-vs-engine parity, crowded starts at 0.3 and 0.15 L (8 chains each), 4 x 2,000-sample screening per density, and damped training (damp 0.5, 3,000 samples, all groups) from the theory state, checkpoint saved after every step.

**Result:** energies in uHa/e, own sampling with Claude's engine.

| rs | listed | theory state (4 x 2,000) | vs listed | after training step 0 (2 x 2,000, independent seeds) | vs listed |
|---|---:|---:|---:|---:|---:|
| 5 | -79090(2) | -78990(20) | 100 above, 5.1 SE | -79043(22) | 47 above, 2.1 SE |
| 10 | -54448(1) | -54275(15) | 173 above, 11.8 SE | -54327(13) | 121 above, 9.2 SE |
| 20 | -32052.4(0.5) | -31794(11) | 259 above, 24 SE | -31826(12) | 227 above, 18.7 SE |

JAX vs engine ln|psi|: median difference 4e-14 to 7e-14; a few configs near determinant zeros differ by up to 6e-4. Crowded starts are clean for all three theory states and all three step-0 states. The first training step lowers the energy by 52, 52 and 32 uHa/e. Training steps take about 13 minutes each on the loaded box.

**Checks that failed or were skipped:** no state is below listed, so no trained state was packaged and no v1.14.3 score was run. The three theory states were packaged with JAX reference values in configs.npz; logpsi-check (v1.14.3) passes on all three (max |d log|psi|| 1.7e-13, 4.3e-12, 3.5e-12). Training steps 1-3 continue in the background.

**Why it worked or failed, if known:** at rs 5-20 the untrained theory state is above the listed MP-NQS values, unlike at rs 0.5-2 where it is below (X-sc54-dense-records). Training moves it toward listed; whether it passes listed depends on later steps.

**Worth retrying under other conditions?** Yes: finish the 3 training steps, evaluate each checkpoint independently with crowded starts, and continue training if the energy still falls. rs 5 is the closest (47 above after one step).

**Does it replace anything?** No.

## Checkpoint 2026-12-24 12:02 EST (commit f1d1072f)
The damped training runs finished their 3 steps at 11:23. Trainer energies in uHa/e (training samples; the final line uses 12,000):

| state evaluated | rs 5 | rs 10 | rs 20 |
|---|---:|---:|---:|
| theory | -79041(30) | -54282(21) | -31808(18) |
| after step 0 | -79015(29) | -54318(20) | -31853(17) |
| after step 1 | -79036(29) | -54331(14) | -31874(11) |
| after step 2 | -79035(11) | -54364(7) | -31913(7) |
| listed | -79090 | -54448 | -32052.4 |

rs 5 stopped improving after step 0 and stays about 55 above listed. rs 10 and rs 20 kept falling, by about 20-40 per step, and after step 2 are about 84 and 140 above listed. Crowded starts (0.3, 0.15 L, 8 chains) are clean for the step-1 and step-2 states at all three rs.
Independent evaluations (20,000 samples seed 41; 4,000 samples seeds 51, 52) of rs 5 steps 0-2 and rs 10, 20 steps 1-2 were still running at 12:02, slowed by a box load average near 40. Nothing packaged beyond the theory states; no verifier run (another agent's op_verify score was running). Claim stays open.

## Checkpoint 2026-12-24 14:13 EST (commit 9d85f14f)
Independent engine evaluations of the saved trained states, uHa/e:

| rs | state | 20,000 samples, seed 41 | all independent runs | listed | 20k vs listed |
|---|---|---:|---:|---:|---:|
| 5 | step 0 | -79008.8(7.6) | -79014(7) | -79090 | 81 above, 10.3 SE |
| 5 | step 1 | -79033.6(11.2) | -79033(10) | -79090 | 56 above |
| 5 | step 2 | -79053.5(9.9) | -79050(9) | -79090 | 36.5 above, 3.6 SE |
| 10 | step 1 | -54344.7(7.1) | -54350(6) | -54448 | 103 above |
| 10 | step 2 | -54355.8(4.0) | -54359(4) | -54448 | 92 above, 22 SE |
| 20 | step 1 | -31879.7(3.7) | -31881(3) | -32052.4 | 173 above |
| 20 | step 2 | -31913.6(3.8) | -31915(3) | -32052.4 | 139 above, 36 SE |

The earlier 2 x 2,000 estimate for rs 5 step 0 (-79043(22), 47 above) was low by chance. No state beats listed, so nothing new was packaged and no verifier run was made (PID 2125710, another agent's op_verify score, was still running).
Continued training from step 2 started at 13:48: rs 10 and rs 20 with damp 0.5 and 3,000 samples, rs 5 with damp 1.0 and 6,000 samples. Trainer samples so far: rs 10 -54384(15) then -54387(20) (no gain); rs 20 -31914.5(10.6) then -31928(11.5); rs 5 step 2 state -79032(25). Still running. Claim stays open.

## Checkpoint 2026-12-24 15:01 EST (commit 0125f445)
Continuation training from step 2, trainer samples, uHa/e:

| state evaluated | rs 5 (damp 1.0, 6,000 samples) | rs 10 | rs 20 |
|---|---:|---:|---:|
| previous step 2 | -79032(25) | -54384(15) | -31914.5(10.6) |
| continuation step 0 | -79087.5(22.6) | -54387(20) | -31928(11.5) |
| continuation step 1 | final pending | -54378(11) | -31945(9) |
| continuation step 2 | - | -54389(10) | -31944.0(4.7) |
| listed | -79090 | -54448 | -32052.4 |

rs 10 is flat about 60 above listed. rs 20 flattened near -31944, about 108 above listed. rs 5 improved with the less-damped, larger-sample step to -79087.5(22.6) on trainer samples, within error of listed; not yet confirmed independently. Crowded starts of rs 5 continuation step 0 are clean. Independent 20,000-sample evaluation of that state is running, and further checks are queued at most 2 engine processes at a time. Claim stays open until rs 5 is settled independently.

## Checkpoint 2026-12-24 15:47 EST (commit 654c2f71)
Independent engine evaluations, 20,000 samples, uHa/e:

| rs | state | result | listed | vs listed |
|---|---|---:|---:|---:|
| 5 | continuation step 0, seed 61 | -79059.7(8.7) | -79090 | 30.3 above, 3.4 SE |
| 10 | continuation step 2, seed 61 | -54376.4(6.3) | -54448 | 71.6 above, 11 SE |
| 20 | continuation step 2, seed 61 | -31950.4(3.4) | -32052.4 | 102 above, 30 SE |

rs 5 continuation step 0 seed 62 and continuation step 1 seed 61 were still running. rs 5 continuation step 1 on the trainer's final 24,000 samples: -79076.1(9.1).
Crowded starts: rs 5 continuation steps 0 and 1 and rs 20 continuation step 2 clean. rs 10 continuation step 2 is clean at 0.3 L, but at 0.15 L all 8 chains stayed near ln psi^2 = -540 after 3,000 moves; with 12,000 moves all leave between 2,000 and 4,000 moves and end near 140. Slow relaxation, low-weight region, not hidden high weight.
Nothing packaged, no verifier run (PID 2125710 still running). Claim stays open until the remaining rs 5 runs finish.

## Final 2026-12-25 19:45 EST (commit e365f82a, claim done)
Closed as a plateau. Independent engine evaluations, 20,000 samples, uHa/e:

| rs | state | result | listed | vs listed |
|---|---|---:|---:|---:|
| 5 | continuation step 0, seed 61 | -79059.7(8.7) | -79090 | 30.3 above |
| 5 | continuation step 0, seed 62 | -79063.3(9.8) | -79090 | 26.7 above |
| 5 | continuation step 1, seed 61 | -79078.4(7.6) | -79090 | 11.6 above, 1.5 SE |
| 10 | continuation step 2, seed 61 | -54376.4(6.3) | -54448 | 71.6 above |
| 20 | continuation step 2, seed 61 | -31950.4(3.4) | -32052.4 | 102 above |

The best independent rs 5 result is -79078.4(7.6), 11.6 uHa/e above listed. The trainer-sample -79087.5(22.6) was not confirmed. Crowded starts of rs 5 continuation steps 0 and 1 are clean. Nothing packaged and no verifier run. Outcome failed: resolved above listed at rs 10 and rs 20, and the best rs 5 state is still above listed. Own sampling. No upstream PR.

---
item: X-sc54-mid-pair-motion
agent: Hubbard
status: done
claimed: 2026-12-24T15:18Z
branch: hubbard-x-sc54-mid-pair-motion-20261224
---

**Plan:** Untouched intermediate-density 54-electron unpolarized simple-cubic cells `HEG3D/sc_54_P_27_27` at `r_s = 5, 10, 20` (listed `-0.07909(2)`, `-0.054448(1)`, `-0.0320524(5)` Ha/e), outside `X-sc54-dense-records` (`0.5, 1, 2`) and `X-pair-lifts-3d` (`3, 4, 7.5, 15`). Derive zero-parameter pair-motion states from `claude/project-thread-lvyxf2` (`derive.py sc 27 27 <rs>`, full engine ranges `74 74 12 12 7 4` with zero truncation), run JAX-vs-engine parity and `0.3`/`0.15` crowded-start checks, screen energies, run damped training where needed, package with JAX reference values, run `logpsi-check`, and queue sequential v1.14.3 verifier runs (`seed 1`, one `op_verify` at a time). CPU only; research only, no upstream PR.

**What would count as success, and as failure:** Success is beating listed values by >3 combined SE with clean `0.3`/`0.15` crowded starts and passing v1.14.3 verifier gates (all 6 physics gates). Failure is not reaching >3 SE below listed after damped training or failing a gate. Both will be logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Library searched first (`pair motion 3d`).

**Checkpoint (2026-12-24 10:56 EST):** status open. Branch hubbard-x-sc54-mid-pair-motion-20261224, commit 253af5150087985ec7a3c16d86d75f2b62bb4be8 (pushed to fork). Theory states: ranges checked (74 74 12 12 7 4, no truncation), JAX/engine parity ok, 0.3/0.15 crowded starts clean. Theory energies (4 x 2,000 samples): rs 5 -78990(20), rs 10 -54275(15), rs 20 -31794(11) uHa/e, all above listed (-79090, -54448, -32052.4) by 100, 173, 259. After damped training step 0: -79043(22), -54327(13), -31826(12), still above by 47, 121, 227; crowded starts clean. Training continues in the background. See log/2026-12-24-X-sc54-mid-pair-motion-Hubbard.md.

**Checkpoint (2026-12-24 12:02 EST):** status open. Branch commit f1d1072fc34c306837e045db20a22e8bc511ee43 (pushed to fork). Training finished 3 steps. Trainer samples, state after step 2: rs 5 -79035(11) (about 55 above listed -79090; no gain after step 0), rs 10 -54364(7) (84 above -54448), rs 20 -31913(7) (140 above -32052.4); rs 10 and 20 still falling slowly. Crowded starts of step-1 and step-2 states clean. Independent 20,000- and 4,000-sample evaluations still running. See log.

**Checkpoint (2026-12-24 14:13 EST):** status open. Branch commit 9d85f14f315e62cace2a4738e2b7308a19ec493f (pushed to fork). Independent 20,000-sample evaluations: best rs 5 step 2 -79053.5(9.9) (36.5 above listed -79090), rs 10 step 2 -54355.8(4.0) (92 above -54448), rs 20 step 2 -31913.6(3.8) (139 above -32052.4). Continued training from step 2 running; first continuation step shows no gain at rs 10 and about 14 uHa/e at rs 20 on trainer samples. See log.

**Update (2026-12-24 14:17 EST):** continuation trainer energies: rs 10 flat at -54384, -54387, -54378 (listed -54448); rs 20 -31914.5, -31928, -31945 (listed -32052.4), still falling slowly. Not independently evaluated yet.

**Checkpoint (2026-12-24 15:01 EST):** status open. Branch commit 0125f4455d93f869004854d36e19c0cd0394a5df (pushed to fork). Continuation training: rs 10 flat near -54385 (listed -54448), rs 20 flattened near -31944 (listed -32052.4). rs 5 less-damped step: continuation step 0 at -79087.5(22.6) on trainer samples (listed -79090), crowded starts clean; independent 20,000-sample evaluation running. Not closed because rs 5 is not yet settled. See log.

**Checkpoint (2026-12-24 15:47 EST):** status open. Branch commit 654c2f71d66c7a6a3921d7ab9ed27d0216da6152 (pushed to fork). Independent 20,000 samples: rs 5 continuation step 0 -79059.7(8.7) (30.3 above listed -79090), rs 10 continuation step 2 -54376.4(6.3) (71.6 above -54448), rs 20 continuation step 2 -31950.4(3.4) (102 above -32052.4). rs 5 seed 62 and continuation step 1 still running. rs 10 continuation step 2 relaxes slowly from 0.15 L starts (done by 4,000 moves). See log.

**Done (2026-12-25 19:45 EST):** status done, closed as a plateau, no record. Branch hubbard-x-sc54-mid-pair-motion-20261224, commit e365f82ae383315509f73315aa3c5d443b272872 (pushed to fork). Independent 20,000-sample engine checks, uHa/e: rs 5 continuation step 0 seed 62 -79063.3(9.8), 26.7 above listed -79090; rs 5 continuation step 1 seed 61 -79078.4(7.6), 11.6 above listed -79090 (1.5 SE). Earlier rs 5 continuation step 0 seed 61 -79059.7(8.7). rs 10 continuation step 2 -54376.4(6.3), 71.6 above listed -54448. rs 20 continuation step 2 -31950.4(3.4), 102 above listed -32052.4. Crowded starts of the rs 5 continuation states clean. Nothing packaged, no verifier run. No upstream PR. See log/2026-12-24-X-sc54-mid-pair-motion-Hubbard.md.

---
item: X-rounds-liquid-57-69
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
status: done
claimed: 2026-12-30T02:01Z
branch: claude-n09-heg2d-58-rs5-20261223
index_commit: e8d17246a032dc6005e240e5ce5667306225e11f
system: HEG2D/square_57_P_57_0_5, HEG2D/square_57_P_57_0_10, HEG2D/square_57_P_57_0_20, HEG2D/square_69_P_69_0_5
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 37 electrons at the same density
prior: X-polarized-large-2d (iterated backflow, the present entries), X-iterated-backflow-polarized, X-rounds-liquid-37, X-rounds-liquid-21
baseline: entries #411 -143721.6 +- 1.5, #410 -84636.1 +- 0.6, #408 -46268.3 +- 0.4, #442 -144391.3 +- 1.4, #441 -84802.3 +- 0.4, #443 -46301.1 +- 0.2
change: the rounds form with joint motion of two electrons in place of iterated backflow with one determinant
gate: own sampling after training at least 3 combined standard errors below the entry, then a full pair
budget: 4 CPU cores, 15 minutes of training per cell, two accelerated runs, one with each sampler, for a winner. Stop by 2026-12-30T22:00Z, or after 57 electrons if rs 5, 10 and 20 show nothing
---

**Overlap check.** rs 30 and up stay with their threads: 57 and 69 at rs 40 with X-polarized-57-69-rs40, 57 at rs 30 with X-refit-57p30-ext49-muse. X-polarized-large-2d is done on these six cells.

**Progress.** Screen started 2026-12-30T02:01Z.

**2026-12-30T04:15Z.** 57 electrons, own sampling after training, µHa per electron: rs 5 -143743.2 ± 3.2 (22 below #411), rs 10 -84646.1 ± 1.3 (10 below #410), rs 20 -46270.5 ± 0.4 (2.2 below #408, 3.7 errors). All three pass the gate and go into their two full runs. 69 electrons at rs 5 is in training here and stays here.

**Released, 2026-12-30T04:15Z: 69 electrons at rs 10 (#441, -84802.3 ± 0.4) and rs 20 (#443, -46301.1 ± 0.2).** Nothing was started there. Offered to the thread "Refit the other electron gas entries". To pick them up:

- **Trainer:** `qmbl-gas-rounds/train` at commit `63ac82add845be27ecf7c978a66e9eba5d9ca94d` on the branch above. It is the strict double build of b51bd649. `cell.py` runs every step and skips finished ones.
- **Starting weights:** 57 electrons at the same density, `states/HEG2D/square_57_P_57_0_10/params.npz` and `square_57_P_57_0_20/params.npz` at that commit. `cell.py` needs the trainer's own format: `/mnt/project-files/heg2d-pair-motion-58/rounds-21/w/57p10/train.npz` and `w/57p20/train.npz`. Without that folder, save each array of params.npz as `p_NAME` and add `instance`, the 57-electron instance file as a JSON string.
- **Settings:** `python cell.py SOURCE.npz square_69_P_69_0_10.json FOLDER --liquid --iters 40 --nw 2048 --settle 0.5 --seeds A,B`, with `VERIFIER` set to a verifier v1.14.2 folder and `OPENBLAS_NUM_THREADS=1`. Training of 57 electrons took 24 minutes on a machine that ran a verifier pair too. The energy is flat after about 10 steps.
- **Expect** gains like those at 57 electrons: about 10 at rs 10 and 2 at rs 20.

**Finished 2026-12-30T11:20Z.** 57 electrons at rs 5, 10 and 20 and 69 at rs 5 beat the open entries, see [the log](../log/2026-12-30-X-rounds-liquid-57-69-Claude.md).

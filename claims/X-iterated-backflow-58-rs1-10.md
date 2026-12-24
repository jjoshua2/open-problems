---
item: X-iterated-backflow-58-rs1-10
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-24T02:20Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The state and trainer of N-09 on HEG2D square 58 (29+29) at rs 10 (PR #76), then rs 1 (PR #134). Then rs 20 (PR #75), unless X-own-energy-cells, which lists that cell too, has already run it: we look there first. Start from the rs 5 weights with the pair part scaled, retrain, then the crowded-start tests and two full runs with the verifier's two samplers. CPU only.

**What would count as success, and as failure:** Success is an energy below our open entry and below every published variational value by more than 3 combined standard errors, with both full runs qualified and no stuck or gaining cluster. At rs 1 it also has to beat the rival entry #210 (-205366.6 ± 27.8). Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows the N-09 log.

**State, 2026-12-24T05:55Z:** rs 10 done: -85519.5 ± 1.1 µHa per electron over two full runs. rs 20 is trained (about -46357 on training samples) and on its way to the two full runs, so X-own-energy-cells can skip 58 electrons at rs 20 or start from this state. rs 1 follows. Weights: branch above, `qmbl-heg2d-iterated-backflow/`.

**Closed 2026-12-24:** all three beat our entries and every listed variational value: rs 10 -85519.5 ± 1.1, rs 20 -46359.8 ± 0.5, rs 1 -205621.5 ± 21.9 (255 ± 35 below #210). See the log of the same name.

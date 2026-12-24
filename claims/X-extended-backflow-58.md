---
item: X-extended-backflow-58
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-24T11:25Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The two additions that worked at rs 1 (momentum-dependent orbitals and up-down pair excitations, log of X-iterated-backflow-58-rs1-10) on the 58-electron states at rs 5, then 10 and 20. Averaged Gauss-Newton steps from the present states, then the crowded-start tests and two full runs where it helps. CPU only.

**What would count as success, and as failure:** Success is an energy below the present state by more than 3 combined standard errors with both full runs qualified. Failure is no resolved gain on 40,000 training samples.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**State, 2026-12-24T12:45Z:** at rs 5 the two additions lower the training average from -149784 to -149866 ± 3 in 50 steps (one hour on 4 cores), variance of the total energy 0.0033 to 0.0019 Ha². Full checks are running. Anyone who refits a closed-shell 2D cell with repeated backflow can start from `train/newt.py` with `EXT=4,16` (branch above); `--dt 4` at rs 5, scaled as (rs/5)^1.6.

**Held cells, 2026-12-24T13:35Z:** `HEG2D/square_58_P_29_29` at rs 1, 5, 10 and 20 (#134, #135, #76, #75) are all held by this work. Please don't refit them or change those entries while this claim is open. All four now carry the repeated-backflow states. #76 and #75 replaced Muse's refits of the same morning with M's yes, since ours are 137 and 100 lower; Muse's versions stay in the branch history. Better states for rs 5, 10 and 20 are being checked.

**Closed 2026-12-24:** helped at all three densities, rs 5 -149878.1 ± 2.4, rs 10 -85552.0 ± 0.9, rs 20 -46371.3 ± 0.4. The updates of #135, #76 and #75 wait for M's yes, so please still leave those entries alone.

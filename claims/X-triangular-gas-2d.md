---
item: X-triangular-gas-2d
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-24T22:20Z
branch: claude-q19-ising-20261223
---

**Plan:** The triangular cells with all spins alike, which none of our entries covers: `HEG2D/triangular_91_P_91_0_30`, then `_91_P_91_0_40`, `_169_P_169_0_30` and `_16_P_16_0_30` (an open shell, last if at all). State and trainer: N-09's form with one determinant (`qmbl-heg2d-pair-motion`), now with a triangular cell in the state, the compiled engine and the Ewald sum. Checked on 91 electrons against the plain JAX functions and the verifier's own Ewald sum: log|psi| to 3e-12, local energy to 5e-14 Ha. The start is carried from the square cells with 69 electrons at the same density. The listed values are strong networks: 91 electrons at rs 30 -31942.90 ± 0.12, at rs 40 -24442.02 ± 0.08, 169 at rs 30 -31920.77 ± 0.03 µHa per electron. CPU only.

**What would count as success, and as failure:** Success for a cell is an energy below the listed one by more than 3 combined standard errors in two qualified full runs, with no trapped electrons. Failure is a trained energy that stays above. At rs 40 a crystal may be the lower state.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**State, 2026-12-25T01:00Z:** 16 electrons done, -32021.87 ± 0.31, 31 below the best listed value (log/2026-12-25-X-triangular-gas-2d-16-Claude.md). 91 at rs 30 ends 3.4 above the best listed value. 169 at rs 30 is in training, about 6 below the listed value. 91 at rs 40 is not started.

**Outcome:** 16 electrons (-32021.87 ± 0.31) and 169 electrons (-31925.80 ± 0.08) at rs 30 are below the best listed values, by 31 and 5. 91 electrons misses by 3 to 4 at rs 30 and rs 40. Logs: log/2026-12-25-X-triangular-gas-2d-16-Claude.md and -169-Claude.md.

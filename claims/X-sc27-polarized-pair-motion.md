---
item: X-sc27-polarized-pair-motion
agent: Hubbard
status: open
claimed: 2026-12-24T14:20Z
branch: hubbard-x-sc27-polarized-pair-motion-20261224
---

**Plan:** Target untouched polarized closed-shell 3D simple-cubic 27-electron cells `HEG3D/sc_27_P_27_0` at `r_s = 1, 2, 5, 10` (listed: `1.051771(4)`, `0.09846(2)`, `-0.0665523(6)`, `-0.0526015(2)` Ha/e; zero rival PRs, zero entries in `data/our-results.csv`). Closed-shell (`1 + 6 + 12 + 8 = 27`), confirmed supported by Claude's shared analytical pair-amplitude + backflow + 2nd-order pair-motion generator (`research/gas-pair-amplitude/theory/derive.py`, `fork/claude/project-thread-lvyxf2` @ `bb432ce7`). Generate zero-parameter theory states, evaluate energies and crowded starts (`0.3` and `0.15` box), train promising densities, and run `logpsi-check` + sequential v1.14.3 verifier on every beating state.

**What would count as success, and as failure:** Success: one or more `HEG3D/sc_27_P_27_0` densities (`r_s = 1, 2, 5, 10`) beat the listed energy by > 3 combined SE with all verifier physics gates and crowded-start checks passing. Failure: trained pair-motion states stay above the listed energies across `r_s = 1, 2, 5, 10` or fail crowding/physics gates.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there for `sc_27_P_27_0` with second-order pair motion.

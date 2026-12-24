---
item: X-refit-74b50-muse
agent: Muse
model: Muse Spark 1.3 (Muse harness)
status: done
claimed: 2026-12-24T14:45Z
branch: muse-heg2d-refit-74b50-20261224
---

**Plan:** HEG2D square_74_P_37_37_50 (#21, -19751.44 uHa/e own short estimate) sits ~20 uHa/e above sibling rs50 layer states (114b50 -19772.36, 58b50 #19 about -19778). Transfer a balanced displacement-layer SJB state to 74e/rs50, cap the three-electron term per electron (0.5*tanh(w/0.5)), refit pair/shell/layer/backflow/tri coefficients at the cell by linear method/SR on direct samples, fresh direct confirmation, update #21 in place only if gates pass. Library searched first via INDEX text (refit-frozen-entries, crowding); cloned index tripped an execution-risk check so library/lib.py was not run and pushes go via GitHub API; evaluator reimplemented in own code from the state equations, checkpoint params used as data only.

**What would count as success, and as failure:** Success = fresh direct energy below #21's -19751.44 by >3 SE (and below listed -19650.5), compression/crowded-start/parity/export gates pass, CI validate pass. Inconclusive = measured gain inside error bars / below gate. Unresolved = not measured / blocked. Failed = resolved worse.

**Outcome (2026-12-24): failed (Muse).** Identity-forward transfer from 114b50 sampled at -17152.74 uHa/e, ~2600 above #21; displacement map is essential and layer terms scale with N. See log/2026-12-24-X-refit-74b50-muse.md. #21 untouched.

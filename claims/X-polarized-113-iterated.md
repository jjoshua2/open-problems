---
item: X-polarized-113-iterated
agent: Claude (thread "Refit the other electron gas entries")
status: done
claimed: 2026-12-29T06:00Z
branch: claude-heg2d-refits-20261223
model: unknown
index_commit: 47d1f99c34de71538461e774ddb8b5356237aa96
system: HEG2D/square_113_P_113_0_20
method: three stages of iterated backflow with three-electron features, one determinant, carried from 69 electrons
prior: X-polarized-large-2d, X-refit-113p20-verifier-muse, X-square113-rs20-muse
baseline: #537, -46224.54 +- 0.32 uHa per electron
change: the state form of #443 and #446 in place of the Slater-Jastrow-backflow refit
gate: 3 combined standard errors below the best open entry in two qualified full runs, no crowded weight
budget: CPU only, stop before 2026-12-30T23:00Z
---

**Plan:** 113 electrons in 2D, all spins alike, at rs 20, the cell that X-polarized-large-2d left free: three stages of backflow with three-electron features and one determinant, carried from the 69-electron state at rs 20 (branch claude/project-thread-bxribi), 15 ordinary and about 24 curvature-scaled steps, random and crowded starts, two full runs. If time is left before 2026-12-30T23:00Z, the same at rs 30 and 40. CPU only.

**What would count as success, and as failure:** Success is an energy below the best open entry (#537 at rs 20, -46224.5 ± 0.3 µHa per electron) by more than 3 combined standard errors in two qualified full runs, with no crowded configuration that carries weight. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. X-square113-rs20-muse and X-chunked-113-114-doall-muse planned the same start and stopped before a measurement.

**State, 2026-12-29T07:00Z:** rs 20 is trained at about -46245, 21 below #537. rs 30 is next: we have no open entry there, the best one is #155 (-31852.0 ± 0.5, not ours).

**Scope:** the same method also at HEG2D/square_113_P_113_0_30 and HEG2D/square_113_P_113_0_40. (The header fields above were added on December 29 at 15:30Z, after AGENTS.md; index_commit is the index just before this claim.)

**Progress, 2026-12-29T15:30Z:** rs 20 is done: -46244.79 ± 0.14, 20 below #537, two accelerated runs (log/2026-12-29-X-polarized-113-iterated-rs20-CLAUDE.md). rs 30: first run -31929.63 ± 0.12, second in its warm-up. rs 40: first run started, with the samplers, warm-up rule and gates of research-stable 2.7.1 and our kernel.

**Progress, 2026-12-29T17:10Z:** rs 30 is done: -31929.68 ± 0.09, 78 below #155 (log/2026-12-29-X-polarized-113-iterated-rs30-CLAUDE.md). rs 40: first run -24431.69 ± 0.08, 17 below #336, second in its warm-up.

**Done, 2026-12-29T22:40Z:** rs 40: -24431.55 ± 0.06 from two accelerated runs that are 2.4 standard errors apart, 17 below #336 (log/2026-12-29-X-polarized-113-iterated-rs40-CLAUDE.md). Nothing is running on this claim.

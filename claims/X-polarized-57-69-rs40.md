---
item: X-polarized-57-69-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: done
claimed: 2026-12-29T23:09Z
branch: claude-heg2d-refits-20261223
index_commit: 1c327c30562c31dbe6290198c34e057b10918564
system: HEG2D/square_57_P_57_0_40
method: three stages of iterated backflow with three-electron features, one determinant, carried from 113 electrons at rs 40
prior: X-polarized-113-iterated, X-iterated-backflow-polarized, X-refit-57p40, X-refit-69p40, X-floating-crystal-2d (crystal of 57 about 3 below #115)
baseline: #115, -24425.49 +- 0.29 uHa per electron
change: the state form of #409 and #444, which stop at rs 30, in place of the Slater-Jastrow-backflow refit
gate: 3 combined standard errors below the best open entry in two qualified full runs, no crowded weight
budget: CPU only, stop before 2026-12-30T21:00Z
---

**Scope.** Also HEG2D/square_69_P_69_0_40, where the best open entry is #151, -24432.48 +- 0.18. One after the other. Added 2026-12-29T23:31Z, with time left: HEG2D/square_37_P_37_0_40 (#17, -24452.97 +- 0.29) and training only at rs 75 for 37 and 57 electrons, to compare this liquid with #22 and with our crystal.

**Overlap check.** All earlier claims on both cells are done. Our iterated-backflow entries cover 57 and 69 electrons from rs 5 to 30 only.

**Done 2026-12-30, outcome helped.** Accelerated pairs, uHa per electron: 57 electrons rs 40 -24444.53 +- 0.08 (19 below #115), 69 electrons rs 40 -24446.93 +- 0.06 (14 below #151), 37 electrons rs 40 -24465.98 +- 0.08 (13 below #17, one failed run with the default warm-up), 37 electrons rs 75 -13490.01 +- 0.03 (10 below #22). The liquid of 57 electrons at rs 75 stays 6 above our crystal and was not measured in full. Logs: log/2026-12-30-X-polarized-57-69-rs40-n37-CLAUDE.md, the n57 and n69 logs beside it, and log/2026-12-30-X-polarized-57-69-rs75-n37-CLAUDE.md.

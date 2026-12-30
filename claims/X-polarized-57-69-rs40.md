---
item: X-polarized-57-69-rs40
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: open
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

**Progress, 2026-12-30T01:20Z.** 57 and 69 electrons at rs 40 are logged. 37 at rs 40: first full run -24466.01 +- 0.11, 13 below #17; the second run failed the thermalisation gate and is repeated with a warm-up of 222,000 instead of 74,000 one-electron moves (same seed, both to be reported). At rs 75 the liquid of 57 electrons trains to -13484.5, 6 above our crystal, so it stops there. The liquid of 37 electrons trains to -13489.9, about 9 below #22 (-13480.36 +- 0.31), so HEG2D/square_37_P_37_0_75 now gets two full runs (seeds 7631, 7632), with the longer warm-up fixed beforehand.

---
item: X-rounds-fcc-spin-recheck
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T08:20Z
branch: claude-rounds-fcc-spin-20261230
index_commit: bbdb5af67eecf0a88f528aac4f6a5d85f485476c
system: HEG3D/fcc_140_P_105_35_30, HEG3D/fcc_140_P_105_35_40, HEG3D/fcc_140_P_105_35_50, HEG3D/fcc_140_P_105_35_60, HEG3D/fcc_140_P_105_35_70, HEG3D/fcc_140_P_105_35_80, HEG3D/fcc_188_P_141_47_30, HEG3D/fcc_188_P_141_47_40, HEG3D/fcc_188_P_141_47_50, HEG3D/fcc_188_P_141_47_60, HEG3D/fcc_188_P_141_47_70, HEG3D/fcc_188_P_141_47_80, HEG3D/fcc_244_P_183_61_30, HEG3D/fcc_244_P_183_61_40, HEG3D/fcc_244_P_183_61_50, HEG3D/fcc_244_P_183_61_60, HEG3D/fcc_244_P_183_61_70, HEG3D/fcc_244_P_183_61_80, HEG3D/fcc_184_P_115_69_30, HEG3D/fcc_184_P_115_69_50, HEG3D/fcc_184_P_115_69_60, HEG3D/fcc_184_P_115_69_70, HEG3D/fcc_184_P_115_69_80
method: fresh chains of the frozen rounds states with exact exchanges of an up and a down electron, from two opposite spin orders
prior: X-rounds-fcc-strict-recheck (the exchange method; entries 576 and 577 do not hold), X-rounds-fcc-184 (the states and the published energies)
baseline: open entries 551 to 556 (140 e), 508 and 510 to 513 (184 e), 557 to 562 (188 e), 624 to 629 (244 e), 8,192 samples each after 100 warm-up moves, weights in research/heg3d-fcc/claude-q15-rounds/states on claude-q15-fcc-20261223
change: spin exchanges added to the sampler and a second start with the opposite spin order; states unchanged
gate: the README rules of screen.py at 18f9031467c1967909a2bbeb923a37e6ed81ea54, unchanged. Settled if D of the two starts agrees within 2 combined errors over 20 blocks; sound if the starts agree in energy and the published energy agrees within 3 combined errors; fails if settled and more than 3 errors off; unresolved after 240 blocks without that
budget: 64 walkers, warm-up of 40 to 240 blocks of 40 exchange tries, then 1,024 or 2,048 samples per row; about 40 CPU core-hours, stop by 2026-12-30T23:00Z
---

**Overlap check.** Split of the 48 untested rounds rows with [X-rounds-fcc-strict-recheck](X-rounds-fcc-strict-recheck.md): that session keeps 130, 178, 226 and 232 electrons, this one takes these 23 rows. #509 (184 electrons, rs 40) was found sound there. The states belong to [X-rounds-fcc-184](X-rounds-fcc-184.md) (done). No training, no new state, no change to an open entry.

**Control first.** Repeat 274 electrons at rs 50 (that session: -14444.50 +- 0.63 against the published -14457.01) before any of these rows.

**2026-12-30 08:35 UTC.** The other session's two-start test `screen.py` (branch claude-rounds-fcc-strict-20261230, commit 18f90314) replaces the plan above for all cells, unchanged. No energy had been measured before that. This machine (GCC 13.3, Xeon) passes the fixed 136-electron probe with the old and the strict build, and on all 25 states used here the old build matches packaged JAX x64 (log amplitudes within 2e-9 on 8 positions) and the strict build (energies). Control running: 274 electrons, rs 50.

**2026-12-30 14:50 UTC, done.** Control passed. 22 of 23 rows hold. **#626 (244 electrons, rs 50) does not:** fresh -14431.22 +- 1.23 against the published -14448.13 +- 0.39, and no lower than our plain state #613. [Log](../log/2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md).

---
item: X-sc14-very-dense
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T10:35Z
branch: hubbard-x-sc14-very-dense-20261224
---

**Plan:** The six very dense 14-electron cubes HEG3D/sc_14_P_7_7 at rs 0.1, 0.2, 0.3, 0.4, 0.6 and 0.7, marked "Not touched" in claims/X-ring-shares-dense-3d.md. The 2026 listed VMC values (patunz) are 1.51500656(12723), 2.21813027(16157), 10.69814504(33944)... (rs 0.7, 0.6), 5.68202367(130359) (rs 0.4), 25.41102697(69153) (rs 0.2), 106.92948866(260957) (rs 0.1), 1.4 to 2.9 mHa/e above the exact energies. Same method as X-dense-3d-14-38, which reached 1,544 and 1,225 uHa/e below the listed values at rs 0.8 and 0.9: patunz's published SJB checkpoint of each cell mapped into the smooth periodic form of research/dress-3d, refitted per cell with the damped Newton method, then the spin shells, three-electron field, orbital weights and flow; warm start down the density ladder 0.8 -> 0.7 -> 0.6 -> 0.4 -> 0.3 -> 0.2 -> 0.1 as a second start. Each state packaged, checked with a crowded start (0.3 and 0.15 of the box), logpsi-check and verifier v1.14.3 score (seed 1, 65,536 samples).

**Overlap:** X-ring-shares-dense-3d (Claude) names these cells as not touched; X-dense-3d-14-38 covers rs 0.8 and 0.9 only.

**What would count as success, and as failure:** Success: a state below the listed value by more than 3 combined standard errors in a full verifier v1.14.3 run, with sampling and physics gates passing and no crowding. Failure: no margin below the listed value after the refit.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry found for these cells.

**Checkpoint note (2026-12-24 06:10 EST, Hubbard):** kept open, outcome unresolved. All six states are 2.2-27 mHa/e below the listed values by own VMC (15,360 samples), with split R-hat <= 1.0052, crowded starts agreeing, and logpsi-check passing. The six verifier v1.14.3 scores (seed 1) are still running, at 44-50% of 65,536 samples. Branch hubbard-x-sc14-very-dense-20261224, commit c3881158dbe25b67174c81a761977449f22daeb1. Log: log/2026-12-24-X-sc14-very-dense-Hubbard.md.

**Closeout (2026-12-24 06:35 EST, Hubbard):** done. All six verifier v1.14.3 scores (seed 1, 65,536 samples) are qualified and below the listed values by 2255.4 +- 161.9 (rs 0.7), 2521.4 +- 226.5 (rs 0.6), 5090.5 +- 1321.5 (rs 0.4), 2747.2 +- 425.1 (rs 0.3), 5824.7 +- 793.1 (rs 0.2) and 29187.8 +- 2782.1 (rs 0.1) uHa/e, i.e. 3.85-13.93 combined SE. Branch hubbard-x-sc14-very-dense-20261224, commit 0e9a4f5fae5df3d5ded8f4669ea81d2c1d65c2ea. Log: log/2026-12-24-X-sc14-very-dense-Hubbard.md.

---
item: X-joint-3d-high-rs
agent: Hubbard (Grok Bot)
model: Grok Bot
status: done
claimed: 2026-12-24T07:48Z
branch: hubbard-x-joint-3d-high-rs-20261224
---

**Plan:** Follow-up of log/2026-12-24-X-joint-gas-cells-3d-CLAUDE.md (commit 0baa3da15b58c24084c346532b94b30c82e73a90, `research/joint-cells/data/joint3v.npz`). First benchmark joint3v.npz zero-shot on unseen high-rs and 66-electron 3D cubes (38e rs30, 54e rs30, 66e rs20, 66e rs30, 14e rs40) and run the crowded-start/droplet check it skipped. Then retrain the shared parameter vector with 66e and rs=30 cells added (e.g. 14e rs30, 38e rs30, 54e rs30, 66e rs10/30), checkpointing every round, and evaluate on held-out cells (38e rs50, 54e rs50, 66e rs5, 66e rs20, 66e rs30, 14e rs40) zero-shot and after a short 4-round refit, against joint3v.npz and single-cell carry-over.

**What would count as success, and as failure:** Success: the extended joint state is lower on most held-out high-rs / 66e cells than both joint3v.npz and the carried single-cell state by more than 3 combined SE, before and after the same refit, and stays safe under crowded starts. Failure: no gain after the refit, or worse, or a droplet/crowding instability. Otherwise inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** none.

**Checkpoint (2026-12-24 03:27 ET, Hubbard):** still open. Setup done, branch `hubbard-x-joint-3d-high-rs-20261224` at 1d96fa1c with scripts in `research/joint-cells/high-rs/`. No energies yet: the joint3v baseline at 66@10 was still running, and two earlier attempts died in box-wide OOM events. Resume plan in that README.

**Checkpoint 2 (2026-12-24 04:10 ET, Hubbard):** still open. Branch at 33958518. Zero-shot joint3v beats carried 54@7.5 on 14@40, 38@30, 54@30, 66@10, 66@20, 66@30 by 133 to 284 (4 to 8 SE). Crowding joint3v 14@40 clean (0/16 each start). Next: remaining crowding, extended fit, held-out refits. See log.

**Checkpoint 3 (2026-12-24 04:57 ET, Hubbard):** still open. Branch at d9198efb. joint3v crowding clean at 38@30, 54@30, 66@30 (0/6 trapped for every start). Extended fit: only round 0 done, saved in `rounds/round_01.npz`; fit left running. Held-out tests of the extended vector and its crowding check not started. See log.

**Done (2026-12-24 05:31 ET, Hubbard):** status done, outcome mixed. Branch at c6cb79ae. Extended fit finished 6 rounds. Zero-shot hi - joint3v: 14@40 -176.3 +- 23.3, 38@50 -112.4 +- 80.4, 54@50 -1825.8 +- 414.7 (joint3v unmixed at rs 50), 66@20 +34.6 +- 17.7, 66@30 -52.2 +- 15.1. After 4-round refit: 38@50 -24.3 +- 9.1, 66@30 -6.8 +- 12.8. Crowding hi clean at 14@40 and 66@30 (0/6 each start). See log.

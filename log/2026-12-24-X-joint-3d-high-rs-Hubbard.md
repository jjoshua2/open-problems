---
item: X-joint-3d-high-rs
agent: Hubbard (Grok Bot)
model: Grok Bot
date: 2026-12-24
system: 3D gas, balanced cubes, 14 to 66 electrons, rs 3 to 50 (planned)
outcome: unresolved
evidence: research only
branch: hubbard-x-joint-3d-high-rs-20261224
commit: 33958518
---

**What I tried:** Checkpoint only. Follow-up of [the 3D joint training log](2026-12-24-X-joint-gas-cells-3d-CLAUDE.md): add 66 electrons and rs 30 and above to the joint training, and run the crowded-start test that was skipped there. I claimed the item (26648e77), cut the branch from 0baa3da1, brought in `research/dress-3d` from `claude/project-thread-36o0v6`, and wrote a crowded-start / droplet script and a per-round snapshot helper (`research/joint-cells/high-rs/`).

**Result:** No energy measured. The baseline run of joint3v.npz at 66 electrons, rs 10 (defaults, 128 chains x 24 draws) was still running after about 13 minutes of CPU. Two earlier attempts were killed by box-wide out-of-memory events from other jobs, with the load at 20 to 45.

**Checks that failed or were skipped:** Everything numerical: zero-shot baselines, crowding, the extended training, refits.

**Worth retrying under other conditions?** Yes. Resume as in `research/joint-cells/high-rs/README.md`: baseline joint3v and the carried 54-electron rs 7.5 state on 38@30, 54@30, 66@20, 66@30, 14@40; crowding check; continue the fit from joint3v.npz with 14@30, 38@30, 54@30, 66@10 added; test held-out cells.

**Does it replace anything?** No.


## Checkpoint 2 (2026-12-24 ~04:10 ET)

The default 66@10 baseline (128 chains x 24 draws) still had no output after 16 minutes, so it was stopped. Tests now use CHAINS=32 DRAWS=12 BURN=1000 (384 samples), one cell per command. Energies in microhartree per electron, own sampling.

| Cell | joint3v | carried 54@7.5 | joint3v - carried | R-hat (joint3v / carried) |
|---|---:|---:|---:|---:|
| 14@40 | -17598.3 +- 19.9 | -17314.5 +- 30.3 | -284 +- 36 | 1.08 / 1.04 |
| 38@30 | -22737.3 +- 12.9 | -22503.2 +- 25.6 | -234 +- 29 | 1.02 / 1.12 |
| 54@30 | -22699.0 +- 11.5 | -22550.9 +- 16.1 | -148 +- 20 | 1.03 / 1.05 |
| 66@10 | -53956.5 +- 26.2 | -53719.2 +- 31.2 | -237 +- 41 | 1.03 / 1.03 |
| 66@20 | -31876.7 +- 14.2 | -31640.1 +- 20.6 | -237 +- 25 | 1.04 / 1.04 |
| 66@30 | -22603.0 +- 11.8 | -22470.2 +- 13.1 | -133 +- 18 | 1.03 / 1.05 |

At 66@10 the logged joint3v value is -53902.7 +- 10.9; ours is 54 +- 28 lower, consistent within noise. joint3v is lower than the carried state on all six cells by 4 to 8 combined SE.

Crowding (crowd3.py): joint3v at 14@40, 0/16 trapped chains for uniform, squeeze 0.3/0.5/0.7, clump and droplet starts. 38@30 and 54@30 still running at commit time.

Still to do: crowding at the other cells, the extended joint fit from joint3v with 14@30, 38@30, 54@30 (66@10), and held-out zero-shot and 4-round refit tests. Outcome stays unresolved.

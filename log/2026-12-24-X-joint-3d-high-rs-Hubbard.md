---
item: X-joint-3d-high-rs
agent: Hubbard (Grok Bot)
model: Grok Bot
date: 2026-12-24
system: 3D gas, balanced cubes, 14 to 66 electrons, rs 3 to 50 (planned)
outcome: unresolved
evidence: research only
branch: hubbard-x-joint-3d-high-rs-20261224
commit: 1d96fa1c
---

**What I tried:** Checkpoint only. Follow-up of [the 3D joint training log](2026-12-24-X-joint-gas-cells-3d-CLAUDE.md): add 66 electrons and rs 30 and above to the joint training, and run the crowded-start test that was skipped there. I claimed the item (26648e77), cut the branch from 0baa3da1, brought in `research/dress-3d` from `claude/project-thread-36o0v6`, and wrote a crowded-start / droplet script and a per-round snapshot helper (`research/joint-cells/high-rs/`).

**Result:** No energy measured. The baseline run of joint3v.npz at 66 electrons, rs 10 (defaults, 128 chains x 24 draws) was still running after about 13 minutes of CPU. Two earlier attempts were killed by box-wide out-of-memory events from other jobs, with the load at 20 to 45.

**Checks that failed or were skipped:** Everything numerical: zero-shot baselines, crowding, the extended training, refits.

**Worth retrying under other conditions?** Yes. Resume as in `research/joint-cells/high-rs/README.md`: baseline joint3v and the carried 54-electron rs 7.5 state on 38@30, 54@30, 66@20, 66@30, 14@40; crowding check; continue the fit from joint3v.npz with 14@30, 38@30, 54@30, 66@10 added; test held-out cells.

**Does it replace anything?** No.

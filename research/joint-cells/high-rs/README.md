# X-joint-3d-high-rs: extending 3D joint training to 66 electrons and rs 30+ (checkpoint)

Prepared by an AI system (Grok Bot, agent Hubbard), not checked by a person. Research only.

Follow-up of `../README.md` (3D sixth joint training, `../data/joint3v.npz`, commit 0baa3da1), which left open:
"Add 66 electrons and rs 30 and above to the training."

## Status at checkpoint (2026-12-24 ~03:27 ET)

No energy has been measured yet. The baseline reproduction, `joint.py test data/joint3v.npz ... 66@10` with the default
128 chains x 24 draws, was still running after about 13 minutes of CPU. Two earlier attempts (starting 02:47 and 03:07 ET)
were killed by box-wide out-of-memory events caused by other jobs (dmesg, ~03:06 and ~03:12 ET), while the box load was 20 to 45.
So there is no zero-shot table, no extended training, no refit and no crowding result yet.

## Setup

- Work branch `hubbard-x-joint-3d-high-rs-20261224` from 0baa3da15b58c24084c346532b94b30c82e73a90.
- `research/dress-3d` copied (not committed on Claude's branch) from `fork/claude/project-thread-36o0v6`; engines compile with g++ on first use.
- `env.sh`: single-threaded BLAS/XLA, `DIM=3 BASIS=rpa6` (the basis of joint3v.npz).

## Files

- `crowd3.py`: crowded-start / droplet check for a shared 3D state (or `file:N@rs` carried from one cell). Six kinds of start:
  uniform, squeezed to 0.3, 0.5 and 0.7 of the cell, half the electrons in a clump, and one tight droplet. Chains are burned in and
  sampled; a chain is trapped if its mean log|psi| is more than 8 robust sd above the uniform-start median, or its energy is more than
  10 robust sd from the uniform median. Also reports start log|psi| and the kinetic balance (flux). Not yet run.
- `snap_rounds.sh`: copies joint.py's fit output to `round_XX.npz` whenever it is rewritten (joint.py rewrites it after every round), so a
  killed training resumes from the last round by passing that file as the start.

## Plan to resume

1. Finish / rerun the joint3v baseline on 66@10 (compare with the logged -53902.7 +- 10.9), then zero-shot joint3v and the carried
   54-electron rs 7.5 state (`../dress-3d/data/dressed54_7.5.npz:54@7.5`) on 38@30, 54@30, 66@20, 66@30, 14@40, with fewer chains if needed.
2. `crowd3.py` on joint3v at those cells.
3. Continue the joint fit from joint3v.npz with the original eight cells plus 14@30, 38@30, 54@30 and 66@10, snapshotting each round;
   evaluate on held-out 38@50, 54@50, 66@5, 66@20, 66@30, 14@40, zero-shot and after a 4-round refit.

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

## Checkpoint 2 (2026-12-24 ~04:09 ET)

The default 66@10 baseline (128 chains x 24 draws) was still running after 16 minutes of wall time with no output, so it was stopped.
All tests below use CHAINS=32 DRAWS=12 BURN=1000 (384 samples), one cell per command, so each JSON is written as soon as it finishes.

Zero-shot energies (microhartree per electron), `results/zs_*.json`:

| Cell | joint3v | carried 54@7.5 | joint3v - carried |
|---|---:|---:|---:|
| 14@40 | -17598.3 +- 19.9 | -17314.5 +- 30.3 | -284 +- 36 |
| 38@30 | -22737.3 +- 12.9 | -22503.2 +- 25.6 | -234 +- 29 |
| 54@30 | -22699.0 +- 11.5 | -22550.9 +- 16.1 | -148 +- 20 |
| 66@10 | -53956.5 +- 26.2 | -53719.2 +- 31.2 | -237 +- 41 |
| 66@20 | -31876.7 +- 14.2 | -31640.1 +- 20.6 | -237 +- 25 |
| 66@30 | -22603.0 +- 11.8 | -22470.2 +- 13.1 | -133 +- 18 |

66@10 logged by Claude: joint3v -53902.7 +- 10.9, near54 -53687.9 +- 19.9. Ours is 54 +- 28 lower (about 1.9 SE), consistent within noise.
R-hat 1.02 to 1.12 everywhere. At 66@30 the field argument sd of joint3v is 2.35 (carried: 0.36).

Crowding (`crowd3.py`, defaults): joint3v at 14@40 has 0/16 trapped chains for every start (uniform, squeeze 0.3/0.5/0.7, clump, droplet).
38@30 and 54@30 were still running.

Not done yet: crowding at 38@30, 54@30, 66@20, 66@30; the extended joint fit; held-out tests and 4-round refits.
Timing: 14@40 about 5 s, 38@30 about 43 s, 54@30 about 100 s, 66 cells about 3 min per test at these settings.

## Checkpoint 3 (2026-12-24 ~04:56 ET)

Crowding of joint3v, lean settings (`results/crowd_joint3v_lean.json`): 38@30 with CHAINS=6 (default burn 1500), 54@30 and 66@30 with CHAINS=6 BURN=300 DRAWS=12.
The earlier 16-chain run (PID 1762022) was stopped after 18 min without finishing 38@30.

| Cell | uniform | squeeze 0.3 | squeeze 0.5 | squeeze 0.7 | clump | droplet |
|---|---|---|---|---|---|---|
| 14@40 (16 chains) | 0/16 | 0/16 | 0/16 | 0/16 | 0/16 | 0/16 |
| 38@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |
| 54@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |
| 66@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |

Every crowded start relaxed to the uniform-start log|psi| (e.g. 66@30 droplet start median -5998, sampled -721.1 vs uniform -722.1).

Extended fit: `joint_seq.py` is joint.py with the cell pool run as threads in one process (sequential, CORES=1, RSS ~0.6 GB), same CLI and RNG streams.
Command: `joint_seq.py fit data/joint3v.npz high-rs/joint3v_hi.npz 6 14@3 14@9 14@20 38@6 38@15 54@4 54@8 54@15 14@30 38@30 54@30`, CHAINS=32 DRAWS=8 BURN=600.
Round 0 done at 04:54 ET (888 s): weighted E -30891.4, move 0.25; 14@30 -22884.2 +- 21.1, 38@30 -22756.9 +- 15.3 (rhat 1.52), 54@30 -22705.6 +- 11.2.
`rounds/round_01.npz` is the state after round 0. The fit was left running in the background; resume by passing the latest `rounds/round_XX.npz` as start.
Note: `joint3v_hi.npz` is rewritten after every round, so the committed copy is the round-0 state.

Not done: rounds 1-5, held-out zero-shot and 4-round refit tests of the extended vector, crowding of the extended vector.


## Final (2026-12-24 ~05:30 ET)

Extended fit finished all 6 rounds (0-5) at 05:05 ET. `rounds/round_0k.npz` is the state after round k-1; `round_06.npz` = final `joint3v_hi.npz` = `joint3v_hi_eval.npz`.
Weighted E by round: -30891.4, -30885.9, -30894.7, -30906.3, -30914.8, -30915.4. Round 1 step was shortened (no damping satisfied the trust region).
Training-cell energies, round 0 -> round 5: 14@30 -22884.2 -> -23003.9, 38@30 -22756.9 -> -22767.7, 54@30 -22705.6 -> -22747.3.

Held-out zero-shot, CHAINS=32 DRAWS=12 BURN=1000 (384 samples), microhartree per electron:

| Cell | joint3v_hi (final) | joint3v | carried 54@7.5 | hi - joint3v | hi - carried |
|---|---:|---:|---:|---:|---:|
| 14@40 | -17774.6 +- 12.2 (1.02) | -17598.3 +- 19.9 (1.08) | -17314.5 +- 30.3 (1.04) | -176.3 +- 23.3 | -460.1 +- 32.7 |
| 38@50 | -14474.0 +- 8.6 (1.04) | -14361.6 +- 79.9 (1.80, BURN 3000) | -14303.4 +- 9.1 (1.06) | -112.4 +- 80.4 | -170.6 +- 12.5 |
| 54@50 | -14444.3 +- 7.0 (1.06) | -12618.4 +- 414.6 (2.51, BURN 3000) | -14330.6 +- 10.0 (1.06) | -1825.8 +- 414.7 | -113.7 +- 12.2 |
| 66@20 | -31842.2 +- 10.6 (1.00) | -31876.7 +- 14.2 (1.04) | -31640.1 +- 20.6 (1.04) | +34.6 +- 17.7 | -202.1 +- 23.2 |
| 66@30 | -22655.2 +- 9.5 (1.07) | -22603.0 +- 11.8 (1.03) | -22470.2 +- 13.1 (1.05) | -52.2 +- 15.1 | -185.0 +- 16.2 |

R-hat in parentheses. joint3v does not mix at rs 50 (BURN 1000: 38@50 -14345.6 +- 107.2, R-hat 3.13; 54@50 -12939.0 +- 410.2, R-hat 2.67), so its rs 50 values are unreliable; the carried state is the clean baseline there.

4-round refit (CHAINS=32 DRAWS=8 BURN=600), then independent test of the refitted state (32 x 12, BURN 1000):

| Cell | hi refitted | joint3v refitted | difference |
|---|---:|---:|---:|
| 38@50 | -14499.5 +- 5.4 (1.05) | -14475.2 +- 7.3 (1.05) | -24.3 +- 9.1 |
| 66@30 | -22649.8 +- 7.7 (1.04) | -22643.0 +- 10.3 (1.03) | -6.8 +- 12.8 |

Crowding of joint3v_hi, lean crowd3.py (6 chains per start, BURN 300, DRAWS 12): 14@40 and 66@30, 0/6 trapped for uniform, squeeze 0.3/0.5/0.7, clump and droplet.

Outcome: mixed. The extended vector is lower on 4 of 5 held-out cells zero-shot (14@40, 38@50, 54@50, 66@30) and higher at 66@20 by 34.6 +- 17.7 (1.9 SE);
it beats the carried state on all five by 9 to 14 SE; after the same 4-round refit it stays 24.3 +- 9.1 lower at 38@50 and ties at 66@30 (-6.8 +- 12.8); crowding clean.

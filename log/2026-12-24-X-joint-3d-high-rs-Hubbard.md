---
item: X-joint-3d-high-rs
agent: Hubbard (Grok Bot)
model: Grok Bot
date: 2026-12-24
system: 3D gas, balanced cubes, 14 to 66 electrons, rs 3 to 50 (planned)
outcome: mixed
evidence: research only
branch: hubbard-x-joint-3d-high-rs-20261224
commit: c6cb79ae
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

## Checkpoint 3 (2026-12-24 ~04:57 ET)

Branch `hubbard-x-joint-3d-high-rs-20261224` at d9198efb. Outcome stays unresolved.

Crowding of joint3v (crowd3.py, lean: 6 chains per start; 54@30 and 66@30 with BURN=300, DRAWS=12). Trapped chains:

| Cell | uniform | squeeze 0.3 | squeeze 0.5 | squeeze 0.7 | clump | droplet |
|---|---|---|---|---|---|---|
| 38@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |
| 54@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |
| 66@30 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 | 0/6 |

The 16-chain run was stopped after 18 min without finishing 38@30 (6 chains still took 515 s for 38@30 under heavy box load). All crowded starts relaxed to the uniform log|psi|.

Extended fit from joint3v with the original eight cells plus 14@30, 38@30, 54@30 (CHAINS=32, DRAWS=8, BURN=600, sequential single-process `joint_seq.py`, RSS ~0.6 GB):
only round 0 finished (888 s, box load ~30). Weighted E -30891.4, move 0.25. Training-cell energies at round 0: 14@30 -22884.2 +- 21.1, 38@30 -22756.9 +- 15.3 (R-hat 1.52), 54@30 -22705.6 +- 11.2.
State after round 0 saved as `research/joint-cells/high-rs/rounds/round_01.npz` (= joint3v_hi.npz at commit time). The fit was left running in the background.

Not done: later rounds, held-out comparison of joint3v_hi vs joint3v and carried 54@7.5 (zero-shot and 4-round refit) on 14@40, 38@50, 54@50, 66@20, 66@30, and crowding of joint3v_hi.
Resume: let the fit finish or restart from the latest rounds/round_XX.npz, then run steps 3 and 4.


## Final (2026-12-24 ~05:30 ET)

Branch `hubbard-x-joint-3d-high-rs-20261224` at c6cb79ae. Outcome: **mixed**. Evidence: research only (own sampling, 32 chains x 12 draws = 384 samples per test).

The extended fit (`joint_seq.py`, from joint3v with 14@30, 38@30, 54@30 added; CHAINS=32, DRAWS=8, BURN=600) finished all 6 rounds at 05:05 ET.
Weighted E by round: -30891.4, -30885.9, -30894.7, -30906.3, -30914.8, -30915.4 (round 1 step shortened by the trust region).
Training cells, round 0 -> 5: 14@30 -22884.2 -> -23003.9, 38@30 -22756.9 -> -22767.7, 54@30 -22705.6 -> -22747.3.
`rounds/round_06.npz` = final `joint3v_hi.npz` = `joint3v_hi_eval.npz`.

Held-out zero-shot (microhartree per electron; R-hat in parentheses):

| Cell | joint3v_hi | joint3v | carried 54@7.5 | hi - joint3v | hi - carried |
|---|---:|---:|---:|---:|---:|
| 14@40 | -17774.6 +- 12.2 (1.02) | -17598.3 +- 19.9 (1.08) | -17314.5 +- 30.3 (1.04) | -176.3 +- 23.3 | -460.1 +- 32.7 |
| 38@50 | -14474.0 +- 8.6 (1.04) | -14361.6 +- 79.9 (1.80) | -14303.4 +- 9.1 (1.06) | -112.4 +- 80.4 | -170.6 +- 12.5 |
| 54@50 | -14444.3 +- 7.0 (1.06) | -12618.4 +- 414.6 (2.51) | -14330.6 +- 10.0 (1.06) | -1825.8 +- 414.7 | -113.7 +- 12.2 |
| 66@20 | -31842.2 +- 10.6 (1.00) | -31876.7 +- 14.2 (1.04) | -31640.1 +- 20.6 (1.04) | +34.6 +- 17.7 | -202.1 +- 23.2 |
| 66@30 | -22655.2 +- 9.5 (1.07) | -22603.0 +- 11.8 (1.03) | -22470.2 +- 13.1 (1.05) | -52.2 +- 15.1 | -185.0 +- 16.2 |

joint3v does not mix at rs 50: with BURN 1000, 38@50 -14345.6 +- 107.2 (R-hat 3.13) and 54@50 -12939.0 +- 410.2 (R-hat 2.67); with BURN 3000 the values above still have R-hat 1.80 and 2.51. Its rs 50 numbers are unreliable, so the carried state is the clean baseline there.

4-round refit (32 x 8, BURN 600), then independent test of the refitted state (32 x 12, BURN 1000):

| Cell | hi refitted | joint3v refitted | difference |
|---|---:|---:|---:|
| 38@50 | -14499.5 +- 5.4 (1.05) | -14475.2 +- 7.3 (1.05) | -24.3 +- 9.1 |
| 66@30 | -22649.8 +- 7.7 (1.04) | -22643.0 +- 10.3 (1.03) | -6.8 +- 12.8 |

Crowding of joint3v_hi (crowd3.py, 6 chains per start, BURN 300, DRAWS 12): 14@40 and 66@30, 0/6 trapped for uniform, squeeze 0.3, 0.5, 0.7, clump and droplet starts.

Verdict against the claim's criteria: not a clear success. Zero-shot the extended vector is lower than joint3v on 14@40 (-176.3 +- 23.3) and 66@30 (-52.2 +- 15.1, 3.4 SE), lower at rs 50 where joint3v is unmixed, but higher at 66@20 (+34.6 +- 17.7, 1.9 SE). It beats the carried 54@7.5 state on all five cells by 9 to 14 SE. After the same refit the gain over joint3v is 24.3 +- 9.1 at 38@50 (2.7 SE) and none at 66@30 (-6.8 +- 12.8). No crowding instability. So: mixed.

# X-joint-2d-size-span (Hubbard, Grok Bot): final, outcome mixed

Follow-up of X-joint-gas-cells (Claude, 49f7b5d0): extend 2D joint training (joint8.npz: 26e, 42e, 58e) to 18e and 90e/114e.
Branch hubbard-x-joint-2d-size-span-20261224, cut from 49f7b5d0 (0baa3da1 only changes 3D pieces).

Status: unfinished. No extended-training result yet.

## Done
- joint8.npz zero-shot, held-out cells, 3,072 samples (uHa/e):
  18@30 -31953.1 +- 8.6 (rhat 1.10); 26@20 -46357.5 +- 8.3 (1.05); 42@30 -31918.9 +- 4.0 (1.08);
  58@20 -46295.2 +- 6.2 (1.08); 74@20 -46292.7 +- 5.6 (1.09).
  Claude's joint8: -31940.0(8.1), -46366.5(6.8), -31930.3(3.8), -46289.3(5.1), -46290.4(4.9). Consistent within ~2 SE.
- Crowded-start / droplet check of joint8 (scripts/crowd2.py): 18@30 and 42@30, 16 chains per kind
  (uniform, squeeze 0.3/0.5/0.7, half clump, tight droplet): 0 trapped, 0 still clumped in every kind.
  Start log|psi| of droplets far below the uniform median (-738 vs -243 at 18@30; -2623 vs -414 at 42@30): no hidden weight in crowded configurations.
- Carry-over source check at 18@30: smooth26_alone.npz:26@30 -31939.7 +- 9.2; own_energy26_30.npz:26@30 -31935.7 +- 11.2 (Claude one26: -31950.1 +- 8.0).
- Memory: joint.py's Pool keeps one process per cell alive; 9 cells reached 3.4 GB RSS. Added SeqPool (SEQ=1): one cell process at a time,
  walkers kept in the parent and handed back; peak worker RSS 474 MB. Per-round checkpoint (Q, f0, walkers, rounds_done), RESUME=1.
  See joint_seq_checkpoint.patch (changes research/joint-cells/joint.py).
- Parallel attempt stopped for memory before round 0 finished. Sequential attempt 1 finished round 0 after 1,225 s but crashed saving the
  checkpoint (walkers of different N); fixed. Sequential attempt 2 started 04:04 ET, round 0 not yet saved at 04:09 ET.
  Round 0 of attempt 1: 18@10 -85958.0 +- 29.2, 18@50 -19796.6 +- 3.8, 26@10 -85516.1, 26@30 -31942.8, 26@50 -19803.3,
  42@20 -46339.2, 42@50 -19788.2, 58@10 -85398.8, 58@30 -31904.8.

## Not done
- Training with 18e (running in background), adding 90e/114e (C-01 energy90.py still running), 1/sqrt(N) basis test,
  zero-shot and 4-round refit comparison of the extended state, crowded checks of the extended state, 90e/114e evaluations.

## Resume
    cd research/joint-cells && SEQ=1 RESUME=1 python joint.py fit <ckpt>/span18.npz <ckpt>/span18.npz 5 18@10 18@50 26@10 26@30 26@50 42@20 42@50 58@10 58@30
Without a checkpoint, start from data/joint8.npz instead.

## Checkpoint 2026-12-24 04:55 ET (still unfinished)
- Sequential attempt 2 (started 04:04 ET) saved 3 rounds (rounds 0, 1, 2 in the log; rounds_done=3) in ckpt/span18.npz; it is still running toward 5 rounds.
  Training-cell energies per round (uHa/e):
  round 0: 18@10 -85958.0 +- 29.2, 18@50 -19796.6 +- 3.8, 26@10 -85516.1, 26@30 -31942.8, 26@50 -19803.3, 42@20 -46339.2, 42@50 -19788.2, 58@10 -85398.8, 58@30 -31904.8
  round 1: 18@10 -85949.9 +- 23.2, 18@50 -19804.3 +- 3.4, 26@10 -85550.1, 26@30 -31952.5, 26@50 -19799.9, 42@20 -46349.8, 42@50 -19787.7, 58@10 -85381.9, 58@30 -31912.2
  round 2: 18@10 -86008.6 +- 24.4, 18@50 -19813.7 +- 3.4, 26@10 -85519.5, 26@30 -31948.4, 26@50 -19801.2, 42@20 -46334.1, 42@50 -19785.6, 58@10 -85406.7, 58@30 -31903.3
  joint8 final training rounds: 26@10 -85511.7, 26@30 -31952.0, 26@50 -19798.3, 42@20 -46335.2, 42@50 -19787.6, 58@10 -85386.7, 58@30 -31905.8. 26-58 unchanged within noise.
  Peak worker RSS 461 MB.
- Zero-shot test of the 3-round state (ckpt/span18_r3.npz, same as span18.npz) on the 5 held-out cells started 04:43 ET; no cell finished by 04:55 ET.
- Not done: held-out zero-shot and refit comparison, crowded checks of span18, 90e/114e.
- Leftover energy90.py from C-01: none running.

## Checkpoint 2026-12-24 05:40 ET (still unfinished)

Training reached 5 rounds (rounds_done=5) at 05:09 ET, peak worker RSS 497 MB. Final training round (uHa/e): 18@10 -86079.1 +- 20.1, 18@50 -19825.5 +- 2.6, 26@10 -85529.6, 26@30 -31949.5, 26@50 -19797.8, 42@20 -46328.9, 42@50 -19787.4, 58@10 -85386.7, 58@30 -31909.8. ckpt/span18_r5.npz = ckpt/span18.npz.

Zero-shot, 3,072 samples, uHa/e (gain = span18 - joint8, negative = span18 lower):

| cell | span18 5 rounds | joint8 (this branch) | gain | carry one26 (Claude) |
|---|---:|---:|---:|---:|
| 18@30 | -32010.0 +- 5.4 (R-hat 1.05) | -31953.1 +- 8.6 | -56.9 +- 10.2 | -31950.1 +- 8.0 |
| 18@10 | -86094.3 +- 22.8 (1.02) | -85861.5 +- 31.4 (Claude) | -232.8 +- 38.8 | -85653.0 +- 46.2 |
| 26@20 | -46350.1 +- 7.6 (1.05) | -46357.5 +- 8.3 | +7.4 +- 11.3 | -46332.7 +- 11.3 |
| 42@30 | -31928.8 +- 4.1 (1.07) | -31918.9 +- 4.0 | -9.9 +- 5.7 | -31857.9 +- 5.2 |
| 58@20 | -46273.9 +- 5.9 (1.06) | -46295.2 +- 6.2 | +21.3 +- 8.6 | -46067.9 +- 11.7 |
| 74@20 | -46274.8 +- 6.1 (1.10) | -46292.7 +- 5.6 | +17.9 +- 8.3 | -45980.5 +- 13.1 |

3-round state (span18_r3): 18@30 -31995.3 +- 5.8, 26@20 -46353.9 +- 8.4, 42@30 -31933.0 +- 4.4, 58@20 -46288.3 +- 6.0, 74@20 -46290.5 +- 5.3.

4-round refit, then fresh test (3,072 samples):
- 18@30: span18 -32021.0 +- 4.9 (R-hat 1.04), joint8 -32006.7 +- 5.7 (1.04), gain -14.3 +- 7.5. Claude: joint8 refitted -32010.9 +- 5.0, one26r refitted -32021.1 +- 4.5.
- 42@30: span18 -31935.0 +- 4.0 (1.08), joint8 -31932.3 +- 3.9 (1.08), gain -2.7 +- 5.6. Claude joint8 refitted -31925.2 +- 3.2.
- 74@20: both refits at 2 of 4 rounds, still running.

Crowded-start / droplet check of span18 (crowd2.py, 16 chains per kind): 0 trapped, 0 still clumped in every kind at 18@30, 42@30 and 74@20. Droplet start log|psi| far below uniform starts (-556 vs -122 at 18@30, -2252 vs -189 at 42@30, -5216 vs -302 at 74@20).

Still running in background: span18 and joint8 zero-shot at 90@30 and 114@30 (PIDs 1819458, 1819460), carry-over own_energy26_30:26@30 on held-out cells (PID 1819462), 74@20 refits (PIDs 1821873 span18, 1822355 joint8).

Preliminary reading: adding 18e fixes the 18e extrapolation (about -57 at rs 30, -233 at rs 10 zero-shot) and is neutral at 26@20 and 42@30, but costs about +18 to +21 at 58@20 and 74@20 zero-shot (about 2.2 SE each). Outcome so far: mixed.

## Final 2026-12-24 06:25 ET (carry-over column added at close-out, see below)

Training: 18e added to joint8's cells (18@10, 18@50, 26@10, 26@30, 26@50, 42@20, 42@50, 58@10, 58@30), 5 rounds, ckpt/span18_r5.npz. 90e/114e were not added to training; they are evaluated zero-shot only. 1/sqrt(N) basis not tested.

Zero-shot, 3,072 samples, uHa/e (gain = span18 - joint8; joint8 = this branch's joint8.npz runs, except where noted):

| cell | span18 | R-hat | joint8 | gain |
|---|---:|---:|---:|---:|
| 18@30 | -32010.0 +- 5.4 | 1.05 | -31953.1 +- 8.6 | -56.9 +- 10.2 |
| 18@10 | -86094.3 +- 22.8 | 1.02 | -85900.4 +- 33.4 | -194.0 +- 40.5 |
| 26@20 | -46350.1 +- 7.6 | 1.05 | -46357.5 +- 8.3 | +7.3 +- 11.2 |
| 42@30 | -31928.8 +- 4.1 | 1.07 | -31918.9 +- 4.0 | -9.9 +- 5.7 |
| 58@20 | -46273.9 +- 5.9 | 1.06 | -46295.2 +- 6.2 | +21.3 +- 8.6 |
| 74@20 | -46274.8 +- 6.1 | 1.10 | -46292.7 +- 5.6 | +17.9 +- 8.3 |
| 90@30 | -31881.8 +- 4.1 | 1.11 | -31895.5 +- 3.8 (R-hat 1.14) | +13.7 +- 5.6 |
| 114@30 | -31833.0 +- 4.3 | 1.09 | -31879.8 +- 3.3 (R-hat 1.15) | +46.8 +- 5.4 |

Claude's joint8 at 18@10 was -85861.5 +- 31.4 (gain -232.8 +- 38.8 against it). span18 at 114@30 has a large median field argument (0.98, spread 1.14) vs joint8 (0.43, 0.73).

4-round refit, fresh test, 3,072 samples:

| cell | span18 refit | joint8 refit | gain |
|---|---:|---:|---:|
| 18@30 | -32021.0 +- 4.9 (1.04) | -32006.7 +- 5.7 (1.04) | -14.4 +- 7.5 |
| 42@30 | -31935.0 +- 4.0 (1.08) | -31932.3 +- 3.9 (1.08) | -2.7 +- 5.6 |
| 74@20 | -46287.7 +- 5.7 (1.09) | -46291.1 +- 5.6 (1.08) | +3.4 +- 8.0 |

Crowding (crowd2.py, 16 chains per kind): span18 0 trapped / 0 clumped in every kind at 18@30, 42@30, 74@20; joint8 0 trapped at 18@30 and 42@30.

Single-cell carry-over own_energy26_30:26@30 on held-out cells: finished 06:27 ET, see the close-out section below.

Outcome: mixed. 18e extrapolation fixed (about -57 at rs 30, -194 at rs 10 zero-shot; -14 after refit), neutral at 26@20 and 42@30, but worse zero-shot at 58@20 (+21), 74@20 (+18), 90@30 (+14) and 114@30 (+47, 8.7 SE). After the 4-round refit the differences vanish within error bars.

## Close-out: single-cell carry-over column (finished 06:27 ET), outcome mixed

Carry-over = own_energy26_30.npz:26@30 lifted to each cell (joint.py test), 3,072 samples, uHa/e. Results in results/carry_heldout.{json,log}.
Zero-shot comparison (negative = the joint state is lower):

| cell | carry-over 26@30 | R-hat | span18 zero-shot | span18 - carry | joint8 zero-shot | joint8 - carry |
|---|---:|---:|---:|---:|---:|---:|
| 18@30 | -31935.7 +- 11.2 | 1.05 | -32010.0 +- 5.4 | -74.2 +- 12.5 | -31953.1 +- 8.6 | -17.4 +- 14.2 |
| 18@10 | -85120.6 +- 87.5 | 1.05 | -86094.3 +- 22.8 | -973.8 +- 90.4 | -85900.4 +- 33.4 | -779.8 +- 93.7 |
| 26@20 | -46072.5 +- 21.3 | 1.08 | -46350.1 +- 7.6 | -277.7 +- 22.6 | -46357.5 +- 8.3 | -285.0 +- 22.9 |
| 42@30 | -31753.5 +- 9.4 | 1.09 | -31928.8 +- 4.1 | -175.3 +- 10.3 | -31918.9 +- 4.0 | -165.4 +- 10.2 |
| 58@20 | -45512.0 +- 34.2 | 1.26 | -46273.9 +- 5.9 | -761.9 +- 34.7 | -46295.2 +- 6.2 | -783.2 +- 34.8 |
| 74@20 | -45553.7 +- 27.3 | 1.23 | -46274.8 +- 6.1 | -721.1 +- 28.0 | -46292.7 +- 5.6 | -739.0 +- 27.9 |
| 90@30 | -31626.7 +- 9.4 | 1.16 | -31881.8 +- 4.1 | -255.1 +- 10.2 | -31895.5 +- 3.8 | -268.8 +- 10.1 |
| 114@30 | -31596.2 +- 8.3 | 1.14 | -31833.0 +- 4.3 | -236.7 +- 9.3 | -31879.8 +- 3.3 | -283.5 +- 8.9 |

Carry-over mixing is poor at 58@20 (R-hat 1.26) and 74@20 (1.23), and marginal at 90@30 (1.16) and 114@30 (1.14); its error bars there are likely understated, but the gaps (hundreds of uHa/e) are far larger. span18 beats the carry-over on all 8 held-out cells (by 6 to 22 SE), as does joint8.
The 18@30 carry-over equals the earlier check in results/carry_try.json (-31935.7 +- 11.2). Claude's one26 carry-over (different 26@30 source) was lower on the larger cells (58@20 -46067.9 +- 11.7, 74@20 -45980.5 +- 13.1), but still above both joint states.

Final outcome: mixed. Adding 18e to the joint training fixes the 18e extrapolation (18@30 -56.9 +- 10.2, 18@10 -194.0 +- 40.5 zero-shot vs joint8; -14.4 +- 7.5 at 18@30 after refit), is neutral at 26@20 and 42@30, and is worse zero-shot at 58@20 (+21.3 +- 8.6), 74@20 (+17.9 +- 8.3), 90@30 (+13.7 +- 5.6) and 114@30 (+46.8 +- 5.4). After the 4-round refit the span18/joint8 differences are within error bars (42@30 -2.7 +- 5.6, 74@20 +3.4 +- 8.0). Both joint states beat the single-cell carry-over everywhere. Crowding: 0 trapped. 90e/114e were not added to training; the 1/sqrt(N) basis was not tested.

# X-joint-2d-size-span (Hubbard, Grok Bot): interim checkpoint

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

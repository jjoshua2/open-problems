# C-01 90e rs=30 handoff (Hubbard, 2026-12-23 ~19:25 ET)

Status: 90e NOT concluded. No 90e energies yet from this session.

Box is hit by repeated global OOM events (other jobs allocate 2-3.8 GB; memory.oom.group kills whole groups,
including bash wrappers/supervisors, so no auto-restart survives). Restarts must be manual.

Scripts:
- walk90_c01.py tag outdir start nchains seed [sweeps_per_block=10] [step=1.2]
  tag: base | frozen_half | frozen | stack | stack_half | stack_nocrowd
  start: cont (final walkers of walk90_all_base, block 27, still not equilibrated) | uniform | compressed | crystal
  checkpoints every block to outdir/ckpt.pkl (walkers, RNG, samples, per-chain log|psi| of sampling state and baseline,
  min-nn and cluster diagnostics). Resume = rerun same command.
- run90.sh: restart wrapper (dies with group OOM).
- super90.sh: supervisor keeping up to PAR=3 walks alive (also dies with group OOM). Queue:
  base w90_base_cont cont 32 101; stack w90_stack_cont cont 32 102; frozen_half w90_fh_cont cont 32 103;
  stack w90_stack_compr compressed 16 104; base w90_base_compr compressed 16 105.
  Relaunch: cd /workspace/c01_58_90 && setsid nohup ./super90.sh >/dev/null 2>&1 </dev/null &
  Stop: touch w90_STOP

Step test (b90d.log, from the block-27 walkers): all-electron step 0.6 acc 0.646; 1.2 acc 0.446; 2.0 acc 0.275; 3.0 acc 0.154.
Under load one sweep of 32 chains costs ~15 s.

Progress: only w90_base_compr reached block 1 (compressed start, baseline log|psi| ~ -8049, min nn 1.5 bohr).

Still to do: equilibrate (watch lpb plateau and chain spread), crowded-start relaxation for base and stack,
local energies with energy90.py (checkpointed per sample, ~110 s/sample for 6 states) on equilibrated samples,
paired comparison vs baseline, kinetic balance TL vs TG, split R-hat, then commit to branch and log.
Note: triangular lattice starts have very low log|psi| (-645), so the equilibrium is not the plain triangular lattice.

## Update 2026-12-23 ~20:17 ET (Hubbard)
- super90.sh revised: runs AT MOST ONE 90e walk at a time, launches only if MemAvailable >= 3500 MB, priority queue
  stack_compr -> base_cont -> stack_cont -> base_compr (frozen_half disabled, maxblocks 0). run90.sh stops a walk at MAXBLOCKS.
- w90_stack_compr ran blocks 1-25 (16 chains, ~90 s/block) without being killed. Stopped at block 25 to free the slot for the continuations.
  Mean log|psi| of stack rose steadily -8015 (block 1) -> -6522 (block 25), ~61 per block, still ~6500 below the old baseline walk (-5).
  The cluster expands only slowly: periodic spread 0.102 -> 0.162 (equilibrium ~0.96), pairs closer than 25 bohr 354 -> 225,
  median nn distance ~9-10 bohr (equilibrium ~38), ~12-16 electrons with nn < 5 bohr. No tight-cluster trap with high weight:
  the crowded configurations stay thousands of log units below equilibrium. Relaxation to equilibrium would take ~100 more blocks.
- w90_base_cont started 20:09 ET; blocks 1-2: mean log|psi| -3.95, -2.62, but 6 of 32 chains still lag (lowest -130, -68).
- Still no 90e local energies, paired gain, kinetic balance or R-hat. Claim stays open.

## Update 2026-12-23 ~21:02 ET (Hubbard)
- Around 20:32 and 20:36 ET every compute job on the box stopped at once (memory then showed ~14 GB free, so not a memory-pressure kill of one job). super90.sh and the w90_base_cont walk died both times; I relaunched super90.sh by hand at 20:33 and 20:36 ET, and the walk resumed from ckpt.pkl (blocks 8 and 9). Check with pgrep -af super90.
- w90_base_cont reached block 16/25: mean log|psi| -3.95 (block 1) -> 15.74 (block 16), median 20.0, still rising ~1.2-1.5 per block, so not yet plateaued. Lagging chains fell from 9 to 2 (chains 20 at -23.0, 27 at -67.9). Split R-hat of log|psi| over blocks 10-16 is 11.3 (6.4 without the two lagging chains), driven by the upward drift.
- Crowding diagnostics of the continuation are equilibrium-like (median nn ~38.7, spread 0.97, no electrons with nn < 10).
- No 90e local energies yet. energy90.py costs ~110 s per sample for 6 states and must run alone (no other 90e process).
- Diagnostics: lag90.py, rhat90.py, base_cont_diag.txt.

## Update 2026-12-23 ~21:45 ET
- w90_base_cont reached block 25/25 at 21:24 ET with log|psi| still rising (mean 23.06, median 27.2), so it was extended to 35 blocks.
- super90.sh was restarted at 21:28 ET with base maxblocks 35. w90_stack_cont had started at 21:25 ET and was paused after block 1 by touching w90_stack_cont/STOP (checkpoint kept). When w90_base_cont plateaus, remove w90_stack_cont/STOP so the supervisor resumes it.
- At block 31: mean 28.24, median 29.9; chain 27 still lagging at -21.7. No 90e energies scored yet.

## Update 2026-12-23 ~22:24 ET (Hubbard)
- w90_base_cont reached block 35 at 21:47 ET: mean log|psi| 30.08, median 32.09, chain 27 still at -15.2. Still rising, so extended to 45, then 50, then 55, then 65 blocks.
  Block 45: mean 33.96, median 33.41 (median flat 33.0-33.4 over blocks 40-45, mean still +0.3/block).
  Block 50: mean 35.37, median 34.95. Block 55 (22:21 ET): mean 36.83, median 36.90, lowest chain 13.5, no chain below -10.
  Still rising ~0.3 per block in both mean and median; not plateaued. Split R-hat of log|psi| blocks 45-55 is 6.26, blocks 50-55 is 7.83.
  Chain ordering is persistent (Spearman rank correlation of per-chain log|psi| between blocks 50 and 55 is 0.95): chains mix very slowly.
  Crowding stays equilibrium-like (median nn ~40 bohr, spread ~0.015).
- At 21:48:03 ET, between block 35 finishing and the limit being raised, the old supervisor launched w90_base_compr (compressed start) for one block:
  it went from block 1 to block 2 (log|psi| -8049 -> -8004), then was stopped; it is now held by w90_base_compr/STOP. Still one 90e process at a time apart from that ~1 minute.
- w90_stack_cont still paused at block 1 (STOP set). No 90e energies scored yet. Claim stays open.
- Resume: super90.sh runs w90_base_cont to 65; check plateau with lag90.py / rhat90.py before releasing w90_stack_cont.

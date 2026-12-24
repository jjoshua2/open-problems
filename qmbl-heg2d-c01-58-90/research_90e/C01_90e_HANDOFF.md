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

# X-sc54-mid-pair-motion: HEG3D/sc_54_P_27_27 at rs 5, 10, 20 (unpolarized, 54 electrons)

Prepared by an AI system (Grok Bot), research only, no upstream PR. Energies in microhartree per electron (uHa/e).

Listed: rs 5 -79090(2), rs 10 -54448(1), rs 20 -32052.4(0.5).

Code: `gas-pair-amplitude/` and `qmbl-heg3d-pair-amplitude/` copied read-only from Claude's `fork/claude/project-thread-lvyxf2` (bb432ce7).
`gas-pair-amplitude/engine/crowd0315.cpp` is the sc27-polarized copy of `crowd.cpp` with starts in 1.0, 0.3 and 0.15 L, 8 chains per start.

Build (no `make`): `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 <x>.cpp -o <x>` for energy value train crowd0315.

## Theory states
`states/sc54_rs<rs>.txt` from `cd gas-pair-amplitude/theory && python3 derive.py sc 27 27 <rs> ../../../states/sc54_rs<rs>.txt` (logs `states/derive_rs<rs>.log`).
derive.py reports `stars 74 12` at all three rs. The files hold U, Y stars 0..73, S, T stars 0..11, three-electron stars 0..5, 24 lift classes.
Engine ranges used everywhere: `74 74 12 12 7 4`. Range check (`rangecheck.sh`, `runs/rangecheck.out`): on 40 random positions, ln|psi| at
59 59 12 12 7 4, 74 74 12 12 7 4, 90 90 14 14 9 5 and 120 120 16 16 12 6 agree to < 1e-12 (after removing a constant); 24 24 6 6 3 4 truncates badly.
Local energies agree to 3e-8 Ha total or better.

## Parity and crowded starts
- JAX (`qmbl-heg3d-pair-amplitude/state.py`) vs engine ln|psi| (`parity.py`, `runs/parity.out`), 64 configs: median 4e-14 to 7e-14; a few configs near
  determinant zeros differ by up to 6e-4 (engine interpolation there); signs agree.
- Crowded starts (`eval/run_crowd.sh`, `runs/crowd_theory_rs*.log`): every chain from 0.3 L and 0.15 L returns to the ln psi^2 of the uniform starts
  (about 130 at rs 5, 138 at rs 10, 138 at rs 20) within 3,000 moves. Clean at all three rs.

## Theory energies (engine, 4 x 2,000 samples, seeds 5-8, `runs/energy_theory_*`, combination `eval/combine.py`)
| rs | combined | listed | vs listed |
|---|---:|---:|---:|
| 5 | -78990(20) | -79090 | 100 above, 5.1 SE |
| 10 | -54275(15) | -54448 | 173 above, 11.8 SE |
| 20 | -31794(11) | -32052.4 | 259 above, 24 SE |

## Training
`train/train_ckpt.sh rs iters samples damp`: Claude's trainer, all groups U,Y,S,T,L,3v,3a, damp 0.5, 3,000 samples, 3 steps; a watcher copies the
trainer output after every step to `train/ckpt/rs<rs>_d0.5_step<k>.txt`.

## Packaging
`package_configs.py rs state.txt outdir` packs with qmax 74 and writes configs.npz with JAX reference logpsi. `verify/logpsi.sh name` runs the
v1.14.3 logpsi-check. Theory states packaged in `states/packaged/theory_rs<rs>/`; logpsi-check passes (max |d log|psi|| 1.7e-13, 4.3e-12, 3.5e-12).

## Checkpoint 2026-12-24 10:56 EST
Training (3 steps, 3,000 samples, damp 0.5) started 10:32. Step 0 finished at about 10:45 (step 0 evaluates the theory state, then updates and
saves `train/ckpt/rs<rs>_d0.5_step0.txt`). Model forecast gains per step: 41 (rs 5), 41 (rs 10), 59 (rs 20) uHa/e; actual step scale 0.13, 0.13, 0.05.

State after step 0, independent engine evaluation, 2 x 2,000 samples, seeds 31, 32 (`runs/energy_step0_*`, `runs/combined_step0.txt`):
| rs | combined | listed | vs listed | change from theory |
|---|---:|---:|---:|---:|
| 5 | -79043(22) | -79090 | 47 above, 2.1 SE | -52 |
| 10 | -54327(13) | -54448 | 121 above, 9.2 SE | -52 |
| 20 | -31826(12) | -32052.4 | 227 above, 18.7 SE | -32 |
Crowded starts (0.3, 0.15 L, 8 chains) of the step-0 states are clean at all three rs (`runs/crowd_step0_rs*.log`).
No state is below listed, so nothing further was packaged and no verifier score was run. Training continues in the background (steps 1-3);
the watcher keeps saving each step to `train/ckpt/`.

## Checkpoint 2026-12-24 12:02 EST
The damped training runs (3 steps, 3,000 samples, damp 0.5) finished at 11:23. `step<k>` is the state saved after update k;
`final` equals `step2` (the last iteration only evaluates). Trainer energies (training samples, 3,000 per step, 12,000 on the final line):

| line | state evaluated | rs 5 | rs 10 | rs 20 |
|---|---|---:|---:|---:|
| 0 | theory | -79041(30) | -54282(21) | -31808(18) |
| 1 | after step 0 | -79015(29) | -54318(20) | -31853(17) |
| 2 | after step 1 | -79036(29) | -54331(14) | -31874(11) |
| 3 final | after step 2 | -79035(11) | -54364(7) | -31913(7) |
| | listed | -79090 | -54448 | -32052.4 |

rs 5 stopped improving after step 0 (the step-1 model share was 0.00, with 37 low modes). rs 10 and rs 20 kept falling by about 20-40 uHa/e per step.
Crowded starts (0.3, 0.15 L, 8 chains) are clean for step 1 and step 2 at all three rs (`runs/crowd_step1_*`, `runs/crowd_step2_*`).
Independent evaluations started 11:29 (20,000 samples, seed 41: rs 5 steps 0-2, rs 10 and 20 steps 1-2) and 11:42 (4,000 samples, seeds 51, 52, same states).
None had finished at 12:02; the box load average was about 40. They keep running in the background and write to /workspace/x_sc54_mid/runs/.

## Checkpoint 2026-12-24 14:13 EST
Independent engine evaluations of the saved trained states (`runs/energy_step*_n20000_s41.log`, `runs/energy_step*_n4000_s5*.log`,
combination `runs/combined_indep.txt`). uHa/e:

| rs | state | 20,000 samples, seed 41 | 2 x 4,000, seeds 51, 52 | all independent runs | listed | 20k vs listed |
|---|---|---:|---:|---:|---:|---:|
| 5 | step 0 | -79008.8(7.6) | -79022(18) | -79014(7) | -79090 | 81 above |
| 5 | step 1 | -79033.6(11.2) | -79029(20) | -79033(10) | -79090 | 56 above |
| 5 | step 2 | -79053.5(9.9) | -79040(17) | -79050(9) | -79090 | 36.5 above, 3.6 SE |
| 10 | step 1 | -54344.7(7.1) | -54362(10) | -54350(6) | -54448 | 103 above |
| 10 | step 2 | -54355.8(4.0) | -54382(11) | -54359(4) | -54448 | 92 above |
| 20 | step 1 | -31879.7(3.7) | -31888(7) | -31881(3) | -32052.4 | 173 above |
| 20 | step 2 | -31913.6(3.8) | -31919(7) | -31915(3) | -32052.4 | 139 above |

The earlier 2 x 2,000-sample estimate of rs 5 step 0 (-79043(22)) was low by chance; the 20,000-sample run gives -79009(8).
Some runs report a large spread of the linear factor (rs 5 step 2 20k: 35.8); their energies agree with the other runs.

Continued training from step 2, started 13:48 (`train/train_from.sh`): rs 10 and rs 20 damp 0.5, 3,000 samples, 3 steps;
rs 5 damp 1.0, 6,000 samples, 2 steps. Trainer energies so far:
- rs 10: step 2 state -54384(15); after continuation step 0: -54387(20). Listed -54448.
- rs 20: step 2 state -31914.5(10.6); after continuation step 0: -31928(11.5). Listed -32052.4.
- rs 5: step 2 state -79032(25) on 6,000 samples; step scale 0.76, forecast gain 20. Listed -79090.
Still running at 14:13.
Update 14:17: continuation trainer energies. rs 10: -54384(15), -54387(20), -54378(11) (listed -54448), flat. rs 20: -31914.5(10.6), -31928(11.5), -31945(9) (listed -32052.4), still falling slowly. rs 5: step 2 state -79032(25) on 6,000 samples. Not yet evaluated independently; no crowded-start checks of the continuation states yet.

## Checkpoint 2026-12-24 15:01 EST
Continuation training from step 2 (started 13:48). Trainer energies, uHa/e; `step<k>` is the state saved after continuation update k.

| line | state evaluated | rs 5 (damp 1.0, 6,000) | rs 10 (damp 0.5) | rs 20 (damp 0.5) |
|---|---|---:|---:|---:|
| 0 | previous step 2 | -79032(25) | -54384(15) | -31914.5(10.6) |
| 1 | continuation step 0 | -79087.5(22.6) | -54387(20) | -31928(11.5) |
| 2 | continuation step 1 | final pending | -54378(11) | -31945(9) |
| 3 final | continuation step 2 | - | -54389(10) | -31944.0(4.7) |
| | listed | -79090 | -54448 | -32052.4 |

rs 10 is flat near -54385, about 60 above listed. rs 20 fell to about -31944 and flattened there, about 108 above listed.
rs 5: the less-damped step lowered the trainer energy to -79087.5(22.6), within error of listed -79090; the final evaluation of continuation step 1 was still running.
Crowded starts (0.3, 0.15 L, 8 chains) of rs 5 continuation step 0 are clean (`runs/crowd_cont0_rs5.log`).
Independent 20,000-sample evaluation of rs 5 continuation step 0 (seed 61) started 14:54. `eval/queue_cont.sh` then runs, at most 2 engine processes at a time:
crowded checks and 20,000-sample evaluations of rs 20 and rs 10 continuation step 2, rs 5 continuation step 1, and a second seed (62) for rs 5 continuation step 0.

## Checkpoint 2026-12-24 15:47 EST
Independent engine evaluations, 20,000 samples, uHa/e:

| rs | state | result | listed | vs listed |
|---|---|---:|---:|---:|
| 5 | continuation step 0, seed 61 | -79059.7(8.7) | -79090 | 30.3 above, 3.4 SE |
| 5 | continuation step 0, seed 62 | running | -79090 | |
| 5 | continuation step 1, seed 61 | running | -79090 | |
| 10 | continuation step 2, seed 61 | -54376.4(6.3) | -54448 | 71.6 above, 11 SE |
| 20 | continuation step 2, seed 61 | -31950.4(3.4) | -32052.4 | 102 above, 30 SE |

rs 5 continuation training final line (continuation step 1, 24,000 trainer samples): -79076.1(9.1).
The trainer-sample value -79087.5(22.6) for rs 5 continuation step 0 was lower than the independent result.

Crowded starts:
- rs 5 continuation step 0 and step 1: clean at 0.3 and 0.15 L.
- rs 20 continuation step 2: clean.
- rs 10 continuation step 2: clean at 0.3 L, but at 0.15 L all 8 chains were still near ln psi^2 = -540 after 3,000 moves
  (typical value about 140, mean distance 2.70 L). With 12,000 moves (`runs/crowdl_cont2_rs10.log`) every chain leaves that region
  between 2,000 and 4,000 moves and ends near 140. So the 0.15 L starts relax slowly for this state; the trapped region has low weight
  (ln psi^2 about -540), not hidden high weight.


## Final 2026-12-25 19:45 EST (Hubbard): rs 5, 10, 20 closed as a plateau

Independent engine evaluations, 20,000 samples, uHa/e. The two remaining rs 5 logs were finished outside the worktree and are now copied in.

| rs | state | result | listed | vs listed |
|---|---|---:|---:|---:|
| 5 | continuation step 0, seed 61 | -79059.7(8.7) | -79090 | 30.3 above |
| 5 | continuation step 0, seed 62 | -79063.3(9.8) | -79090 | 26.7 above |
| 5 | continuation step 1, seed 61 | -79078.4(7.6) | -79090 | 11.6 above, 1.5 SE |
| 10 | continuation step 2, seed 61 | -54376.4(6.3) | -54448 | 71.6 above |
| 20 | continuation step 2, seed 61 | -31950.4(3.4) | -32052.4 | 102 above |

Best rs 5 independent result is -79078.4(7.6), 11.6 uHa/e above listed -79090 (1.5 SE). The earlier trainer-sample value -79087.5(22.6) was not confirmed. Crowded starts of rs 5 continuation steps 0 and 1 are clean at 0.3 and 0.15 L. No state beats listed, nothing packaged, no verifier run. Closed as a plateau. No upstream PR.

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

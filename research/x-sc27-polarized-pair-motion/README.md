# X-sc27-polarized-pair-motion: HEG3D/sc_27_P_27_0 (rs 1, 2, 5, 10)

Borrowed read-only from Claude's `research/gas-pair-amplitude` and `qmbl-heg3d-pair-amplitude` on
`fork/claude/project-thread-lvyxf2`, commit bb432ce7 (`engine/`, `theory/`, the JAX state). `engine/crowd0315.cpp` is
`crowd.cpp` with starts in 1.0, 0.3 and 0.15 L and 8 chains per start; the copied sc19 version used `w` before it was
declared (does not compile), so the per-chain RNG `5 + 7919 w` is now set inside the chain loop.

Ranges for 27 polarized electrons (derive.py defaults, 74 U/Y stars, 12 S/T stars, 6 three-electron stars):
engine `59 59 12 12 7 0`. Checked: the state files hold stars 0..73 (U, Y), 0..11 (S, T), 0..5 (three-electron), so
nothing is truncated.

Build (no `make` on the box): `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 <x>.cpp -o <x>` for train energy crowd crowd0315 value test.
Run with `OMP_NUM_THREADS=1 nice -n 19`.

Generate: `cd theory && python3 derive.py sc 27 0 <rs> ../states/theory/sc27_polarized_rs<rs>.txt`
Energy: `./energy sc 27 0 <rs> 59 59 12 12 7 0 <state> 200000 <seed>`
Crowd: `./crowd0315 sc 27 0 <rs> 59 59 12 12 7 0 <state> 3000 8`
Train: `./train sc 27 0 <rs> 59 59 12 12 7 0 <start> ../states/trained/rs<rs>_r.txt 3 36000 U,Y,S,T,3v,3a 1 13 100 2`
Pack: `python3 qmbl-heg3d-pair-amplitude/pack.py <state.txt> out.npz 59 27`; package: `python3 package_configs.py <rs> <state.txt> <outdir>`
Background: `./run_bg.sh <log> <cmd...>`


## Final 2026-12-25 19:45 EST (Hubbard): short-budget v1.14.3 score, claim done

Short-budget policy: v1.14.3 `op_verify` score, seed 1, 8,192 samples, all 9 physics gates. Research only, no upstream PR.

`HEG3D/sc_27_P_27_0_1`, trained after step 2 (`states/packaged/trained_rs1_after2`): 1.05172490(325) Ha/e, listed 1.051771(4), 46.1 uHa/e below, z 1.41, `qualified: True`, status `warn`. All 9 physics gates pass. Sampling warnings: rhat 1.0347, ess, thermalisation, tails, modes. `beats_qmbl_bar: false` and `beats_project_bar: false` on this short budget. Own sampling of the same state, 100k seed 77: 1.0517153(67), 55.7 uHa/e below listed (7.1 SE). logpsi-check passes, max |d log|psi|| 6.0e-14 (`verify/logpsi_sc27_rs1.log`). File: `verify/score_sc27_rs1_seed1_s8192.json`.

rs 2 stayed within errors of listed on own sampling; rs 5 and rs 10 theory states were above listed. No upstream PR.

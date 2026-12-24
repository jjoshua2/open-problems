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

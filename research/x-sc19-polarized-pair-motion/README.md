# X-sc19-polarized-pair-motion: HEG3D/sc_19_P_19_0 (rs 1, 2, 5, 10)

Borrowed read-only from Claude's `research/gas-pair-amplitude` and `qmbl-heg3d-pair-amplitude` on
`fork/claude/project-thread-lvyxf2`, commit bb432ce7 (`engine/`, `theory/`, the JAX state). `engine/crowd0315.cpp` is
`crowd.cpp` with starts in 1.0, 0.3 and 0.15 L and 8 chains per start (seed 5 + 7919 w).

Ranges for 19 polarized electrons (derive.py defaults): engine `47 47 10 10 6 0` (54 U/Y stars, 10 S/T stars, 6 three-electron stars).

Build (no `make` on the box): `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 <x>.cpp -o <x>` for train energy crowd crowd0315 value test.
Run with `OMP_NUM_THREADS=1 nice -n 19`.

Generate: `cd theory && python3 derive.py sc 19 0 <rs> ../states/theory/sc19_polarized_rs<rs>.txt`
Energy: `./energy sc 19 0 <rs> 47 47 10 10 6 0 <state> 200000 <seed>`
Crowd: `./crowd0315 sc 19 0 <rs> 47 47 10 10 6 0 <state> 3000 8`
Train: `./train sc 19 0 <rs> 47 47 10 10 6 0 <start> ../states/trained/rs<rs>_r.txt 3 36000 U,Y,S,T,3v,3a 1 13 100 2`
Pack: `python3 qmbl-heg3d-pair-amplitude/pack.py <state.txt> out.npz 47 19`

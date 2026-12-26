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


## Final 2026-12-25 19:45 EST (Hubbard): short-budget v1.14.3 scores, claim done

Short-budget policy: v1.14.3 `op_verify` score, seed 1, 8,192 samples, all 9 physics gates. Research only, no upstream PR.

| row | state | samples | verifier energy (Ha/e) | listed | below listed | z | qualified | warnings |
|---|---|---:|---:|---:|---:|---:|---|---|
| HEG3D/sc_19_P_19_0_1 | theory | 65,536 (full) | 1.04614336(188) | 1.0462415(25) | 98.1 uHa/e | 5.18 | True, status pass | none |
| HEG3D/sc_19_P_19_0_2 | trained | 8,192 | 0.09625974(198) | 0.096303(1) | 43.3 uHa/e | 2.19 | True, status warn | rhat 1.0389, ess |
| HEG3D/sc_19_P_19_0_5 | trained | 8,192 | -0.06728177(102) | -0.06725105(25) | 30.7 uHa/e | 3.02 | True, status warn | rhat 1.0444, ess, thermalisation, tails |

All 9 physics gates pass on all three. logpsi-check passes: rs 2 max |d log|psi|| 9.6e-14, rs 5 3.6e-13 (`verify/logpsi_sc19_rs2.log`, `verify/logpsi_sc19_rs5.log`). rs 2 short-budget `beats_project_bar` is false; own sampling pooled trained rs 2 was 0.0962353(27), 67.7 uHa/e below listed (23 SE). rs 10 further-trained stayed 1.0 uHa/e above listed, so it is not a record. Files: `verify/score_theory_rs1_seed1.json`, `verify/score_sc19_rs2_seed1_s8192.json`, `verify/score_sc19_rs5_seed1_s8192.json`.

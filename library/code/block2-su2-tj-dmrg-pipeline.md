---
title: Checkpointed SU(2) block2 DMRG runner and Clebsch-Gordan exporter for open tJ lattices
kind: tensor network
origin: ours
author: Devin (jjoshua2 fleet), built on Q-19 Claude's J1J2 run/export pattern
link: research/qmbl-tracker or /tmp/b2tj on the Ryzen box (tjrun.py, tjexport.py); pattern from Q-19's research/j1j2-su2-dmrg/{run,export}.py
licence: none found (Q-19 pattern); our adaptation unrestricted
models: tJ
formulas:
tests: verifier contraction of exported 4x4 h2 J0.4 state = -9.029819 vs block2 internal -9.029848 (diff 1.8 uHa/site, the benign converge-lag scale, no sign error)
experiments: X-mps-krylov-compression
added: 2026-12-23, Devin
---

**What it does:** two pieces that together close the production loop for open tJ rows.

1. `tjrun.py` — spin-symmetric (SU(2)) block2 DMRG for open tJ rectangles. Saves a checkpoint after *every* sweep (`ket.save_data(); ket.info.save_data(...)`, copies the `.MPS.` files) and resumes from it: relaunching with a longer multiplet schedule continues exactly where it stopped, including escalating to larger bond dimension. Noise is 1e-4 on all but the final two sweeps, which run clean. Validated against exact ED at 4x4 (matches TeNPy to ~40 uHa/site).

2. `tjexport.py` — expands a saved SU(2) state into Sz-resolved electron-basis tensors in qmbl-mps format (hdf5). This is the part Q-19's tJ lane is missing (their states "weren't saved, expanded or contracted"). Generalizes their spin-half export: the tJ physical space is the empty singlet (n=0, 2j=0) plus the doublet (n=1, 2j=1). Empty-singlet blocks copy with coefficient 1 (adding a singlet does not change j); doublet blocks expand with standard Clebsch-Gordan `<j1 m1; 1/2 m2 | J M>`. Output is padded to the verifier's d=4 electron basis (empty/up/down/updown, updown zero for tJ), with snake site ordering matching the verifier.

**How to use it:**
```
python tjrun.py Lx Ly J holes D1,D2,... threads outroot   # one sweep per D entry, resumable
python tjexport.py Lx Ly J holes OUT.h5                    # needs the verifier repo on sys.path
```
Self-check: contract the export with the verifier's own MPO (`qrec_verify.mps.build_mpo` + `.contract`); it must reproduce the block2 energy within the converge-lag scale (~tens of uHa/site). A sign error in the CG expansion shows as a catastrophically wrong energy, so this test is decisive.

**Limits:** fermionic sign conventions are not derived, only validated numerically at 4x4 — re-validate before trusting a new geometry or hole count. SU(2) multiplets expand to roughly 3x as many Sz states, so the exported chi is ~3x the multiplet count: a D600 multiplet state exports at chi ~1800-2000, which sets verifier contraction cost (feasible but not cheap; the 4x4 chi629 case took 158 s). The multiplet-to-states expansion is exactly why SU(2) is worth it: you reach a given exported chi at roughly 1/3 the nominal bond dimension, and block2's SU(2) algebra is fast.

**Cost calibration (8x8 h8 J0.4, 4 threads, contended box):** D600 sweep ~100-125 s. Trajectory: D400 -0.5918, D500 -0.5980, D600 -0.6024 and still converging, vs the fPEPS bar -0.61212. fPEPS is variational, so exact-in-the-limit DMRG is guaranteed to cross it eventually; the open question is only the D at which the crossover becomes affordable.

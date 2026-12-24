# Original periodic-torus MPS variational improvement, 8×8 Hubbard U=8, 28+28

**Result:** E0/64 ≤ −0.69149573 (rigorous outward decimal after 16× error radii). Raw exact upper:
−114141224512199350492128259279228735742138770627422635890576/165064248401255327915637966472243907267303558389028381484869.
Compared with attributed preceding verified upper −0.68782627, improvement 0.00366946/site. The simpler two-vector [wrap, final χ1280] yields −0.69148690, only 0.00000883/site weaker; final χ1280 diagonal alone −0.69080457. This is a finite-sector variational upper, not exact ground state and not a QMBL improvement over the listed stochastic variational −0.7532/site. No external submission made.

## Attribution and original change

Baseline MPS generator, folded y ordering, cylinder DMRG, wrap Krylov vector, sparse JW MPO and Higham contraction certifier are independently attributed to raidwaleed, public LeftToSolve PR #349888, pinned head 7d706f6fcc8ae0ded448a09ba25883ae7f0e252c, source blob 271d4d407663c044ae9d1c32eace7f33af99f9b3, Apache-2.0. Source, license, NOTICE, 36 exact small Fock controls and audit are kept in sibling lts_hubbard_external_upper349888/, archived in jjoshua2/open-problems research-index at commit 7273375c41b63c12c782d71f1fc6fdb11028455a, research/certified-hubbard-complementary-upper. Initial state and optimizer use fixed source seeds (explicit default_rng(999+k) only in zero-vector fallback), no external assets, no stochastic energy estimate. Our original contribution is **optimizing the actual periodic torus** after the original cylinder state, first additional one-site full sweep, then two-site χ1280 full sweep, and retaining the new variational vectors in a certified multi-state Rayleigh problem. The original baseline's cylinder optimization included only 120 bonds; full torus has 128. The earlier wrap vector remains useful in final trial.

## Exact controls and certification

All physical number block labels checked qR=qL+q(s), finite tensor entries, in-range charges, consistent dimensions for all shared charge labels, and scalar endpoints (0,0),(28,28). One orphan charge sector in baseline wrap checkpoint is an exact absent neighboring zero block (all compatible paths telescope to fixed particle number; missing blocks may be padded zero). Initial strict no-orphan check stopped after saving baseline; baseline_generation.log documents this and resume reuses exact same saved tensors, not altered training. Independent all-pairs periodic Manhattan bond enumeration checks degree 4, 128 bonds; sparse MPO path enumeration exactly matches 64 onsite + 512 signed hopping terms. All 11 local JW matrices independently compared to exact CAR; 36 exact Fraction small-Fock overlap/energy pairs in four spin sectors confirmed enclosure radii, largest observed rounding/radius <0.005.

Trial tensors saved as exact binary32 arrays. Canonicalize to binary64 and interpret resulting arrays as exact dyadics. A legitimate fixed-sector trial for any finite binary64 entries; DMRG/QR/eigen optimization need not be numerically exact. Borrowed Higham spectral error propagation audited separately. For added conservatism all entry radii multiplied by 16; exact rational Rayleigh numerator upper and denominator interval, positive denominator and negative numerator, yield rigorous energy upper with denominator upper. Complete 2×2/3×3/4×4 cross matrices are in result.json and enhance_result.json (center/radius values serialize exact IEEE floats via Python shortest-roundtrip JSON). Final weights, exact norm interval and numerator in enhance_result.json. No heuristic local trace used as proof.

## Result and measured compute

- Attributed baseline regenerated 249 s, saved base + wrap. Baseline two-vector with 16× slack reproduced −0.68782524; zero changes to baseline generation.
- Original torus one-site pass forward + reverse ~58 s, diagonal upper −0.68721772 (base diagonal about −0.686966). Adding this vector to the old pair certifies −0.68805831; previous simpler [wrap,polished] gives −0.68805779. Exact proof result.json, cumulative 375.36 s, peak RSS 961008 KiB during resume (original baseline generation peak 1117896 KiB).
- Original torus two-site χ1280 forward + reverse 269.49 s, actual full torus normalized diagonal −0.69080457. Final 4-vector −0.69149573, 16× radii. Cumulative measured CPU opportunity time ~722.11s, peak 1846388 KiB (1.76 GiB), all single BLAS thread. enhance.log retains optimization traces and pair radii. This meets ~15-minute cloud research budget but full demonstrated regeneration exceeds LeftToSolve 600s single-check contract; no submission. The first 3-vector recipe fits cloud time, but real CI clock needs independent check. Do not claim 600-second portability for the larger witness.

## Replay (no training)

From this folder, with pinned credited source and audit in sibling lts_hubbard_external_upper349888:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u replay_saved.py --enhance

It loads saved binary32 tensors, recanonicalizes, checks all sector/shape conditions and recomputes selected overlap/H pair enclosures, then reconstructs the exact outward quotient and compares raw fraction to final. For first three-vector, omit --enhance. Saved-state replay uses only base_f32.npz, wrap_f32.npz, polished_f32.npz and torus1280_f32.npz for full final candidate, exact file hashes in CHECKPOINTS.sha256. Forward intermediate checkpoints retained but not necessary. Same environment determinism expected; if BLAS/library changes cause new trial dyadics, independently verify its new fraction rather than require exact bit match on another platform.

## Regenerate (no saved checkpoints)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -u explore.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -u enhance.py

explore.py first generates baseline (baseline_source.py exact extracted credited code, with logging and returning tensors), writes local checkpoints, checks baseline and two-site/one-site new trial correlations. If stopped after baseline saving, --resume reloads baseline and continues without repeating. enhance.py reloads polished checkpoint and performs bounded full torus two-site update. Deadline/RSS early-stop guards preserve valid partial trial but may lead to different variational energy on slower hardware; reported measured run completed both sweeps. Reproducibility via regeneration relies on pinned source, algorithm, environment and deterministic numerical backend; saved-state replay preserves the actual state arrays. Compact archive source/log/JSON is sufficient to independently regenerate but not a substitute for checkpoint if exact saved binary state is required. No publication of others' upper as our original; only additional certified improvement credited to our torus optimization.

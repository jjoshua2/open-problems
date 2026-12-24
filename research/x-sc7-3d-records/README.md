# X-sc7-3d-records: 3D 7-electron polarized gas (checkpoint)

Prepared by an AI system (Grok Bot), research only, no upstream PR. Checkpoint, not finished: no state has been sampled or verified yet.

## Listed values and targets (Ha per electron)

The QMBL rows store total energies; divide by 7.

| rs | listed best (total) | listed (Ha/e) | exact target (record book) | room (uHa/e) |
|---:|---:|---:|---:|---:|
| 1 | 7.8425025(245e-6) | 1.1203575(35) | 1.1203461(5) | 11.4 |
| 2 | 0.77595(7e-6) | 0.110850(1) | 0.1108332(5) | 16.8 |
| 5 | -0.4649575(35e-6) | -0.0664225(5) | -0.0664418(37) | 19.3 |
| 10 | -0.3720052(175e-6) | -0.0531436(2.5) | -0.053173(11) | 29.4 |
| 20 | -0.22588265 | -0.03226895(1.5) | -0.0322726(17) (joint fit) | 3.7 |
| 50 | -0.10262623 | -0.01466089(0.15) | -0.0146618(23) | 0.9 |
| 100 | -0.054225815 | -0.007746545(0.1) | -0.0077456(11) | listed below target |

No open or closed upstream PR mentions sc_7.

## Approach

Plane-wave full CI is the natural multi-determinant (like-spin excitation) state for 7 polarized electrons.
Claude's `research/record-book/gas3d/fci.cpp` (branch claude/project-thread-lvyxf2) gives, at cut 6 (81 plane waves), E/N =
1.1205954640, 0.1110402495, -0.0662946690, -0.0530505206 at rs 1, 2, 5, 10, all above the listed values; cut 9 (123 waves) gives
-0.0531095378 at rs 10, still 34 uHa/e above listed. So plain CI cannot win; the plan is CI times a Jastrow (cusp) factor.

`fci_dump.cpp` adds an eigenvector dump to fci.cpp. `expand.py` turns the cubic-symmetry orbit coefficients into individual
determinants (character = sign of the permutation of the HF orbitals). `ciev.cpp` evaluates psi, gradient and Laplacian of the
real-space CI expansion; its Laplacian matches finite differences to ~4e-6 relative at h = 1e-3 (`fd.log`).
`vmc.py` is a checkpointed Metropolis VMC (not yet run to a result).

Files: d6.bin (cut-6 eigenvectors, rs 1, 2, 5, 10, 20, 50), st6_rs10*.npz (expanded determinant states at rs 10, thresholds 0, 1e-3, 3e-4).
Build the evaluator with `g++ -O3 -march=native -fopenmp -shared -fPIC ciev.cpp -o ciev.so`.

## Checkpoint 2 (2026-12-24 06:20 EST)

See `w/README.md`. A JAX Slater-Jastrow-backflow state for the polarized 7-electron cell was written and its derivatives checked,
but the first rs 10 optimization diverged (start energy about +30,000 uHa/e, rising). No result below the listed values yet.

## Checkpoint 3 (2026-12-24 06:57 EST)

See `w3/README.md`. The checkpoint-2 start was not a bare Slater: the cusp term (rs/4) R exp(-R^2) is always on in `pol7.py`.
With it off, the bare Slater at rs 10 samples at -46,882 +- 118 uHa/e (verifier HF -47,014.25), and its kinetic energy matches the
verifier pointwise to 2e-6 uHa/e; the fitted potential differs by up to 0.23 uHa/e. With a repulsive tapered cusp the start is
-51,039 +- 78. Optimized Jastrow + backflow: -52,205 +- 36. Times the cut-6 CI with fixed coefficients, K=112 determinants:
-53,034 +- 44, still about 110 uHa/e above the listed -53,143.6. No crowding or verifier run.

## Checkpoint 4 (2026-12-24 07:45 EST)

See `w4/README.md`. Exact verifier-v1.14.3 Ewald potential in `w4/pol7c.py` (pointwise match within 4e-10 uHa/e at rs 1, 2, 5, 10). Standardized SR with step caps and re-equilibration, symmetry-tied CI shells (12 shells for about 200 determinants). rs 10 joint runs from the K=112 state did not improve: training-batch energy stayed between -52,122 and -52,607 uHa/e, and one run without the per-parameter cap diverged. SR matrix nearly singular (eigenvalues 1e-11 to 12). No new independent VMC, crowding or verifier run; rs 5, 2, 1 not run.

# Hubbard 4x16 open strip: exact-MPS case study and winnability analysis

**Research only. No entry.** Documents the exact-MPS assault on `Hubbard/rectangular-4x16_64_O_28_8` (64 sites, open, U = 8, 28+28 electrons, filling 0.875) and what it taught about convergence economics, ordering, and verification cost. All energies per site unless stated; the incumbent total −43.8636672 = −0.6853698/site.

## Pipeline validation (transferable)

- SU(2) block2 QC-MPO driver validated against exact ED on 4x3 U = 8, 3+3: agreement to 9 decimal places (−0.885857637 vs −0.885857636937). The first probe caught a factor-of-two filling-convention error variationally (energy below the variational floor is impossible): verifier `Nf = 28` means **28 up + 28 down** = 56 electrons, filling 0.875.
- Export to the qmbl-mps format validated end-to-end at machine precision: verifier contraction of the exported 4x3 state matches the block2 expectation to 3.6e-15. Export treats the doubly occupied singlet with coefficient +1 (even particle parity, no Jordan-Wigner sign). Scripts archived on branch `devin-zero-variance-controls-20261225` in the open-problems fork (hubrun.py, hubexport.py).

## Winnability arithmetic (the honest negative)

Liu/Zhai/Peng/Gu/Chan (PRL 2025, arXiv:2502.13454) supply the incumbent ladder, SU(2) multiplets m = 8000/9000/10000/11000/12000 with totals −43.857152/−43.8594176/−43.8611648/−43.8625472/−43.8636672, plus a discarded-weight extrapolation −43.874816. Their m-scaling gains decay 2.27/1.75/1.38/1.12 mHa per +1000 multiplets. The exact answer sits only ~11 mHa total (0.17 mHa/site) below the record: **the row is 99.975% converged**.

Our converged ladder (ysnake ordering, properly converged per stage): chi150 ≈ −0.644, chi300 ≈ −0.656, chi500 = −0.667254302 (×64 = −42.704 total). Memory on this 98 GB box caps production chi near 3000-4000 (MPS tensor memory scales chi^2), short of the m8000+ needed. The incumbent used 8-12x the multiplets this machine can hold. Conclusion: the open 4x16 row is not winnable with plain DMRG here; this extends the same conclusion for cylinders in log/2026-12-24-X-hubbard-strips-dmrg-Claude.md (which predates the block-contraction cost cut — verification is no longer the binding constraint; chi-memory in the DMRG itself is).

## Convergence economics measured (transferable)

1. **Clean-sweep energy drops decay only geometrically with ratio ~0.8.** At chi150 on this system the state was still dropping 1.5 mHa/sweep after 24 clean sweeps; chi150 needs ~40+ sweeps for convergence from a cold start. Fixed 3-clean-sweep schedules leave the state 60+ mHa/site above its converged floor — every chi-scaling analysis on such states is corrupted (see E-242/E-243).
2. **Noise schedule is a second-order lever.** At matched cost (28 sweeps, chi150): geometric-decay noise −0.637622 vs sustained 1e-5 −0.637268 vs 1e-6 −0.637233 vs clean-mostly −0.635990. Geometric decay is mildly best; total sweep count dominates.
3. **Warm starts transfer structure**: production chi500 converged in ~8 clean sweeps from the chi300 warm start vs 40+ cold.
4. **Plateau diagnosis needs care**: on 3x4 a chi64 run plateaued 1.469 mHa above exact and noise-restart did not escape it — but chi128 converged to 0.107 mHa, proving the plateau was the true chi64 floor, not a local minimum. Do not read every plateau as optimizer failure.
5. Exact-referenced small-system ladder (converged, variances measured exactly): gaps 1.3313/0.3451/0.1200/0.00197 at SU2 chi 8/16/32/128 with pairwise power-law exponent converging 2.22 → 1.41 → 1.148 onto the committed universal p ≈ 1.15-1.25, and omega = var/gap monotone increasing 3.0 → 14.8 — the high-energy-residual mechanism quantified.

## What would change the verdict

- Ordering optimization delivering ~3x effective-chi multiplication (test in progress, see ordering-comparison experiment)
- A compressed-H2 contraction making variance measurement cheap at chi 3000+ (calibration measurement in progress)
- Larger-memory hardware

## State of the production run

chi750 stage converging at −0.6741/site as of 2026-12-26 14:00. The run continues overnight as a methods dataset (variance-scaling at production scale) but will not produce a leaderboard entry.

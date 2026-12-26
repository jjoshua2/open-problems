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

## Updates, afternoon of 2026-12-26

- **Ordering on width-4 strips is a marginal lever.** Converged chi300 comparison on Hubbard 4x6 n20: ysnake -0.7191519 vs compressed-Hilbert -0.7164842 — snake-type wins by 2.7 mHa/site, worth only ~1.15x effective bond dimension at the observed chi-scaling gains. Heisenberg 6x6 square saturates at chi120-200 for both orderings (within 0.6 mHa of exact) and cannot discriminate; a frustrated square testbed is needed for the square-geometry question, which remains open.
- **Exact variance measurement at production chi is expensive.** Exact H2 contraction of the dense-chi3287 tJ 6x8 state exceeded 43 minutes and 54 GB RSS without finishing (killed to protect the box). Scaling data point at small size: 12-site dense-chi325 H2 cost 42 s. Feasibility of the chi500-1000 ladder measurements is being calibrated directly; if cubic scaling holds, compression of the squared MPO (validated exact, 324 -> 155 bond, 1.3e-12 agreement, sparsity-aware implementation pending) becomes the critical path for variance work at chi above ~1500 dense.
- **Converged production ladder so far:** chi500 = -0.667254302/site, chi750 converging through -0.6773 at sweep 39. With the paper's extrapolated exact (-0.685544/site) gaps read 18.3 mHa at chi500; the chi-scaling exponent beta is rising (0.53 -> 0.94) as the asymptotic regime approaches, consistent with the alpha diagnostic of E-243.
- **Stripe warning from the paper:** the 4x16 ground state at this doping is a vertical stripe and the paper needed pinning fields to select it. Metastable wrong-stripe convergence is a real risk for any plain-DMRG assault; check hole densities before trusting any converged energy.

## What would change the verdict

- Ordering optimization delivering ~3x effective-chi multiplication (test in progress, see ordering-comparison experiment)
- A compressed-H2 contraction making variance measurement cheap at chi 3000+ (calibration measurement in progress)
- Larger-memory hardware

## State of the production run

chi750 stage converging at −0.6741/site as of 2026-12-26 14:00. The run continues overnight as a methods dataset (variance-scaling at production scale) but will not produce a leaderboard entry.

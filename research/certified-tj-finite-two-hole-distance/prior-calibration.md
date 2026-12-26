# 4×4 t-J deterministic finite-cell pairing calibration

This is a reference/calibration, not a new QMBL open-problem record or a proof of superconductivity.

Hamiltonian H = -t Σ(c†_iσ c_jσ+h.c.) + J Σ(S_i·S_j - n_i n_j/4), no doublons, t=1. Compare 4×4 open and periodic lattices with 0, 1 and 2 holes at J/t = .2,.4,.6 in the minimal |Sz| sector. SU(2) invariance ensures every spin multiplet has a representative in that sector. Full Hilbert dimensions 12,870, 102,960 and 411,840 respectively. The physical hopping sign is (-1) raised to the number of occupied sites strictly between endpoints in the site-major Fock ordering. Hopping and twice the exchange operator are assembled in integer sparse matrices and checked symmetric.

The Lanczos eigensolve is a high-accuracy **numerical** ground-state estimate, not an exact-arithmetic lower bound: residuals are tiny, but a residual alone cannot exclude an unseen lower eigenvalue. We independently reran all 18 combinations (different seed). All energies agreed within 2.7e-14 t, binding energies within 6.8e-14 t, and the nearest-neighbor enrichment relative to uniform within 5.4e-10. We also rounded each eigenvector to signed integer amplitudes and computed the Rayleigh quotient using integer dot products and a checked 64-bit overflow bound. That quotient is a strict variational upper bound regardless of the quality of the eigensolve. No sampling.

## Findings

Δ = E(2 holes)+E(0 holes)-2E(1 hole). Negative Δ means this finite cell favors two holes over two single-hole copies after subtraction of the undoped energy.

| J/t | Open Δ (t) | Periodic Δ (t) | Open NN probability | Periodic NN probability | Open vs marginal null | Periodic vs marginal null |
|---|---:|---:|---:|---:|---:|---:|
| .2 | +.096696 | -.169304 | .170753 | .225247 | .68938× | .84468× |
| .4 | -.156744 | -.348060 | .217867 | .288053 | .95962× | 1.08020× |
| .6 | -.318749 | -.526756 | .246332 | .344514 | 1.15429× | 1.29193× |

Uniform unordered hole-pair probabilities are .2 open and .2666667 periodic. Open boundaries alter the site's hole probability; uniform pair counts are therefore a weak comparison. The improved marginal null samples two independent positions from the exact one-body hole marginal of the two-hole state, conditional on their being distinct. This asks whether nearest-neighbor clustering exceeds a geometry- and density-matched no-correlation null. The open cell at J=.4 has negative Δ but a nearest-neighbor probability slightly BELOW that null. At .2, changing only the boundary conditions flips the binding sign while both states have nearest-neighbor avoidance. At .6, both show local clustering. None of this establishes bulk pairing, a transition point, or off-diagonal long-range superconducting order. Higher sizes, twists, fixed-density comparisons and pairing correlation functions are needed. Pair binding and finite-size effects in this model are well established (Poilblanc et al., https://doi.org/10.1103/PhysRevB.48.3368; Eder, https://doi.org/10.1103/PhysRevB.49.1233). This is a quantitative reproducible calibration, not a priority claim.

## Exact Rayleigh upper and QMBL comparison

Official QMBL instance https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/tJ/square_16_O_h2_J0.4.json uses open 4×4, N_up=N_dn=7, density term, J=.4. Dong et al. (https://doi.org/10.1038/s41535-020-0226-4) supplied a VMC energy -0.56428 ± .00002/site and rounded ED value -0.56436/site. Our numerical ED result is -0.5643667929514266/site, consistent to the reported precision; integer candidate upper bound is exactly -38733620474637/68631997902320 = -0.5643667918536242/site. This beats the published VMC value by 8.679185e-5 t/site (about 4.34 of its reported standard errors), but the benchmark already has an exact reference and is not an open problem. Do not submit it as a new open-problem record.

## Reproduction

Run: OPENBLAS_NUM_THREADS=1 python calibrate_marginal.py
Independent randomized-start repeat: SEED_OFFSET=987 OPENBLAS_NUM_THREADS=1 python calibrate_marginal.py
The original uniform-null-only script and output files are retained to document the refinement. Both scripts have identical Hamiltonian and eigensolve; calibrate_marginal.py adds the marginal null. The JSONL files include every candidate rational Rayleigh upper, residual, energy, runtime and the derived binding results.


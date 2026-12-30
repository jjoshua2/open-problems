# Pyrochlore 2×2×4, 64 sites, periodic

Our estimate is **-0.49837198 ± 0.00002453 S·S per site**. This state improves on the signed quadratic trial in #632. It inherits the projected pair matrix from the work behind #183. The 192 bonds have unit coupling. The state has **Sz = 0 and breaks total-spin symmetry**. On each of 48 adjacent magnetization-one witnesses the total spin-raising sum was nonzero, while the quadratic control cancelled to numerical precision. This test does not quantify the weight outside the singlet sector.

## Fit and implementation

Multiply the signed projected determinant by functions of its first two centered Hamiltonian ratios. The normalized cubic basis uses whitened ratios a and b scaled by 1/4, quadratic and cubic monomials divided by 1 + a² + b², and two functions of a alone together with their Hamiltonian images. Add the first three powers of the diagonal energy divided by 48, each multiplied by the three quadratic-state basis functions, plus one Hamiltonian application to each of the first two diagonal powers. The checkpoint stores the parent, five calibration constants, an arm selector and 27 coefficient slots including inactive zeros. The signed amplitude sums the complete required neighborhoods.

On 24 balanced chains we used a separate 128-row-per-chain calibration and 11,040 fit rows. The fit used 160 determinant sweeps and 96 bridge sweeps, saving every second sweep. One regularized generalized eigenproblem retained rank 21 after removing small overlap eigenvalues. Directions away from the quadratic parent cost 0.20 in total-energy units. Two subsequent held-out screens selected candidates. All coefficients were frozen before either full measurement. The [implementation and training data](https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets) include the parent hashes and the failed and unstable screen comparisons.

The code and checkpoint are released under Apache-2.0. From the linked directory run `bash build-host.sh` offline with Python 3 and g++ with OpenMP. Use `c:fast.so` with `checkpoints/host-64-2.dat` on little-endian Linux x86-64. The file SHA-256 is `2878ab65a03312595c5a410fa8e3d9e7d1b78f59a4d3e38a192df613e12ec84e`. The offline and original builds agreed byte for byte on a common host. [Upstream logpsi-check](https://github.com/quantum-many-body-leaderboard/verifier/tree/d3af78f6beb71468b3fe7e0d35bf298802f002fc) passed in isolation on the 48 fixed configurations. The original reference and guide generation commands are in the linked directory.

## Measurement

[Research verifier 2.10.0](https://github.com/jjoshua2/verifier/tree/248067cfa4da20afa2d92c50c1670c1254aa2b9b) measured the FP64 C host. Each sampler started randomly, completed 4,096 corrected determinant-guided sweeps and 16 ordinary sweeps, and retained all draws. The first used hybrid parallel tempering with four guide refreshes and a physical exchange sweep. The second used ordinary Metropolis exchange with a separately checked compact local-energy calculation.

| Sampler | Seed | Production | Energy per site ± SE |
|---|---:|---:|---:|
| 256 ladders, 16 replicas | 7764201 | 256 × 256 | -0.498367093 ± 0.000033211 |
| 1,024 independent chains | 7764202 | 1,024 × 64 | -0.498377842 ± 0.000036390 |

We use the largest of chain-mean, blocking and integrated autocorrelation errors for each sampler and inverse variance for their mean. The single metadata category captures the chain-based analysis. See the individual error estimates in [log.txt](log.txt). The two results differ by 0.218 combined SE. Both qualified with warnings. No sample clipping, seed changes or screen contributions.

Both scores warned about tails. The minimum Hill fits were 2.15 and 2.53. Neither reported unreliable sigma or a tail stability alert. The largest draws accounted for 2.88% and 2.64% of centered variance, and none of the 32 half-chain fits per score was below two. The second score also warned on log-amplitude R-hat (1.0211) and possible modes (7 of 1,024 chains). Energy R-hat was 1.0076 or lower, the three SE estimators agreed within 12%, and both thermalisation checks passed. Every leave-one-block-out mean remained below −0.49834. These checks support the gain over #632 (−0.49784599 with short warm-up). Sampling errors cannot exclude systematic bias shared by both samplers.

[Original cards, logs, diagnostic reports and plan](https://github.com/jjoshua2/open-problems/tree/565bd3bb744d52321b2e4040135c1a1143860f69/research/trained-cubic-magnets/evidence/64-2) accompany this estimate. The organizer will measure the state independently. Runtime with the organizer’s sampling protocol is untested and may exceed its time limit.

## AI involvement

Codex in ChatGPT Work used custom Python and C++ scripts for the fit, testing, analysis and submission. The project owner set the research question and submission criteria.

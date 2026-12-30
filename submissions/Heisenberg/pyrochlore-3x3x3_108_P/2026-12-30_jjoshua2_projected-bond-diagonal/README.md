# Heisenberg/pyrochlore-3x3x3_108_P

We estimate **-0.49143359 ± 0.00002138** in S·S units per site. This calculation uses the pair orbitals from [#325](https://github.com/quantum-many-body-leaderboard/open-problems/pull/325). The old entry and its checkpoint are unchanged.

## State

Use the signed pairing determinant with equal numbers of up and down spins. Form its first two centered Hamiltonian images, the 12 groups of bond contributions tied by the magnitude of each pair orbital, and products of the first three powers of the centered diagonal energy with the determinant and both images. After fitting the global quadratic, take three Rayleigh–Ritz updates using the projected residual and the previous direction. The final state is a fixed real linear combination in this space. Configuration averages are sampled. Each local Hamiltonian action sums every allowed exchange.

The fit used 48 chains × 640 observations. Independent checks used 128 × 768 observations on a positive sampling density. Fit and screening data are excluded from the estimate above. [Method, controls and reproducible fits](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit).

## Running the state

The [code](https://github.com/jjoshua2/open-problems/tree/e464dd0ffd2c95319aaae976a5dc77034a5ec6f3/research/pyrochlore-size-refit) and checkpoint are available under Apache-2.0. Run `bash host.sh` from that directory with g++ and OpenMP on Linux x86-64. Use `--state c:host.so --params state108.dat`. The binary checkpoint contains the symmetric orbital table, bonds, group assignments and coefficients. There is no external local-energy kernel. The separate QMBL verifier d3af78f6 amplitude check passed. The amplitude fixture is `ref108.npz`. See the attached log for the amplitude check, both samplers and their warnings.

## Measurement

Our [two measurements](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620220) used the separate 108-site guide preview in [verifier PR 33](https://github.com/jjoshua2/verifier/pull/33) at [this commit](https://github.com/jjoshua2/verifier/commit/8cd69713244b5232d5efcbae429c99291da54b96). QMBL independently evaluates submissions. We ran 4096 determinant-guided sweeps with the full-target correction plus 16 ordinary sweeps. The first sampler used hybrid parallel tempering with 256 chains and 16 replicas. The second used 1024 chains with no tempering. Each contributed 65,536 observations. We combined them by inverse variance. The two energies differ by 0.140 combined standard errors.

- First sampler, seed 8810801 — Hill tail index 2.06 (sqrt-n 2.06, 0.1% 2.38).
- Second sampler, seed 8810802 — max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0284, Hill tail index 2.11 (sqrt-n 2.11, 0.1% 2.77), high-log|psi| chains 0.065 at +1.19, weight 0.708.

Both samplers qualified. The research report lists no unreliable sigma seeds, nonfinite fields or skipped kernel checks. Warnings remain relevant, particularly for the tails and the quoted precision.

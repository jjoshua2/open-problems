# SOC 19 crosses the published target

The χ960 state has total energy **−219.76691104318792**, lower by **5.8332233 × 10⁻⁸** than the [frozen variational DMRG target](https://github.com/quantum-many-body-leaderboard/open-problems/blob/c9b083834d0a830a8879eeb9f5e4c00643f75908/targets/v1.json) of −219.76691098485568. The [χ960 pair](checks/soc960/entry.json) and the [χ768 pair](checks/soc768/entry.json) both passed the fork's research protocol. The original complex128 export is [queued in QMBL #641](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641). The [two checks on those bytes](../../log/2026-12-29-X-soc19-submission-Codex.md) passed on 2.7.1. Official remeasurement is pending. The exact ground energy remains unknown. Use totals throughout. The website's six decimal places hide this margin.

[Reproduce the search and checks](https://github.com/jjoshua2/verifier/blob/a8a1e98cbe38451cfbe520e888f611e652c4880d/experiments/impurity/VARIANCE.md) · [Run log](../../log/2026-12-29-X-impurity-variance-step-Codex.md) · [Parent](../impurity-optimizer/checks/large19/first.json) · [Evidence audit](check.py)

The checkpoint is 134,557,960 bytes. Its SHA-256 is `1fa6cd79f870eda19f66af4c3535f619f52b7b397dfb20dd7f7c2602ab8481f5`. Use the [submitted checkpoint](https://github.com/jjoshua2/qmbl-artifacts/releases/download/v2026.12-soc19-chi960/TB-DMFT-SOC_19-chi960.h5) for exact replay. The release size and digest match the submission as of December 30. Regenerated files with changed bytes need a new measurement. Run `python research/impurity-variance-step/check.py` from the index root to check archived numbers and hashes without the solver. This checks consistency across files. It cannot evaluate an absent checkpoint.

## What drove the gain

Start from the previous χ256 state, even block parity, grouped bath channels, arms ordering and seed 7290. Undo the known SOC phases, do one real two-site DMRG sweep per new cap (up to seven local Lanczos iterations), restore phases, and evaluate the complex export. The last two runs start separately from χ640. The table reports time in the solver alone. The step JSON's parent is the input to that invocation, which may include several sweeps.

| Bond cap | Previous cap | Total energy | Energy minus target | Centered variance | CPU s | Evidence |
|---:|---:|---:|---:|---:|---:|---|
| 256 | — | −219.76690555083042 | +5.4340e−6 | 2.60571e−5 | — | [prior pair](../impurity-optimizer/checks/large19/) |
| 320 | 256 | −219.76690854784638 | +2.4370e−6 | — | 30.6 | [cap control](solver/step1-chi320.json) |
| 384 | 256 | −219.7669097326465 | +1.2522e−6 | 6.81224e−6 | 38.9 | [screen](solver/step1-chi384.json) |
| 512 | 384 | −219.76691067600535 | +3.0885e−7 | 2.21831e−6 | 60.5 | [screen](solver/step2-chi512.json) |
| 640 | 512 | −219.7669109132416 | +7.1614e−8 | — | 113.8 | [screen](solver/step3-chi640.json) |
| 768 | 640 | −219.7669109999381 | −1.5082e−8 | 4.22496e−7 | 170.8 | [pair](checks/soc768/) |
| 960 | 640 | −219.76691104318792 | −5.8332e−8 | 1.74697e−7 | 278.4 | [pair](checks/soc960/) |

The gain over our parent is 5.4923575e−6. Both capacity and work increased. The [χ768](solver/cross768.json) and [χ960](solver/cross960.json) checks use a separate TeNPy operator in the original complex basis. They agree with the scorer within 5.7e−13 and 5.7e−14 respectively. These discrepancies measure observed implementation agreement, without bounding all numerical errors. The record comes from warm-started DMRG. No explicit residual correction entered either winning state.

## What exact variance buys

For a normalized state, write $E=\langle H\rangle$, $r=(H-E)\psi$ and $V=\lVert r\rVert^2$. The exact scalar tells us how much squared residual is available. Direction still matters. For a normalized approximate residual $\phi$, estimate the captured fraction as

$$
f=\frac{|\langle\phi|r\rangle|^2}{(1-|\langle\phi|\psi\rangle|^2)V}.
$$

Fit the residual using a variational MPO application in the real basis. Solve the generalized energy eigenproblem on the parent and fitted vector. Recompute the full complex energy. The variance sets the scale of the diagnostic. The projected Hamiltonian and overlap set the coefficient. The requested three fit sweeps gave four actual sweeps in TeNPy.

| Added bond cap | Final cap | Residual captured | Energy change vs χ256 | Initial target gap closed | Same final cap DMRG |
|---:|---:|---:|---:|---:|---:|
| [64](solver/res64.json) | 320 | 23.82% | −9.24481e−7 | 17.0% | −2.99702e−6 |
| [128](solver/res128.json) | 384 | 44.85% | −1.85920e−6 | 34.2% | −4.18182e−6 |

Both predictions matched the export within 5e−13. Only the smaller correction has a [research pair](checks/res64/). Its directly contracted variance fell to 2.16344e−5. Ordinary DMRG won both cap comparisons. Timers cover different work, so this is a capacity comparison. Adding the older χ192 state to the [projected search](solver/recycle.json) lowered the uncompressed energy by 1.98e−10 at χ512. After returning to χ320 the result was 3.5e−11 higher than the two-state export, a tie within our 1e−10 decision threshold.

The two high-cap pairs skipped optional variance. A separate [centered contraction](solver/center960.json) on each frozen file evaluated the square of the shifted operator, exploiting particle number and block parity. This avoids final subtraction of two numbers near 48,300. On χ256, the usual and centered answers differed by 3.16e−11. On χ960 the centered calculation took 372 CPU seconds, with an estimated 3.64 GB working set. Its variance is 149 times smaller than the parent's. The two 512-draw estimates on χ960 were just 0.10% and 0.48% of the contracted value. Use the draws to check the energy. They badly underestimated the second moment on this file.

## What transfers to other systems

[Single steps](one/) and [12-step traces](twelve/) cover open and periodic 10-spin Ising, kagome 12 and 18, periodic 16-spin J1–J2 at 0.2 and 0.5, and 4×4 periodic Hubbard with four electrons per spin and U=8. We checked all seven reference energies by separate diagonalization. The 3,312,400-dimensional Hubbard sector used matrix-free hopping, with a 110-vector Lanczos residual norm of 1.4e−8. Raw exchange energies use Pauli units. Each cell has three related Krylov starts of depths 4, 10 and 18 from seed 7830. These comparisons are descriptive and share starting data.

In the orthonormal basis $\psi,r/\sqrt V$, the off-diagonal Hamiltonian element is $\sqrt V$. Using a spectral upper bound for the other diagonal gave a conservative median first-step gap closure of 8.69%. Measuring that diagonal and minimizing energy gave 16.07%. Minimizing variance along the same line gave 13.29%. The energy minimum wins the one-step comparison by construction. Variance can favor any eigenstate. On [open Ising](twelve/TFIsing-chain_10_O_1.json), depth 10, update four, variance fell from 0.167122 to 0.166936 while energy rose from −11.585810 to −11.575246.

Over 12 steps, saving one search direction and its Hamiltonian image won **21 of 21** comparisons against both other methods. Each used one new Hamiltonian application per update after initialization, plus a final check. History costs extra storage. The median fraction of the initial energy gap left was 4.05% with history, 36.02% with the energy line alone and 35.96% with variance minimization. The median paired improvement factor over the energy line was 6.31. Variance alone beat the energy line in 9 of 21 runs. This is a locally optimal subspace iteration on full vectors.

### Does that survive compression?

A separate test uses a fixed bond limit after each proposed update. Keep the previous accepted compressed iterate and its Hamiltonian image in the history arm. Both arms get 12 attempts, two Hamiltonian applications per attempt, and reject energy increases after compression. Backtracking halves the next interpolation fraction on rejection. The first test has no backtracking and can repeat a rejected step. Each row reports wins, losses and ties for history with absolute tolerance 1e−10. The last columns are medians of the remaining gap divided by the initial gap per trial.

| Cells and start | History W/L/T | Line | History |
|---|---:|---:|---:|
| [Six spin cells, depth 10, no backtracking](compressed/base/) | 35/0/1 | 34.18% | 21.03% |
| [Six spin cells, depth 10](compressed/re10/) | 34/2/0 | 33.62% | 21.03% |
| [Six spin cells, depth 50](compressed/re50/) | 18/15/3 | 71.28% | 71.28% |
| [Four held-out cells, depth 10](compressed/held10/) | 23/1/0 | 30.03% | 19.56% |
| [Four held-out cells, depth 50](compressed/held50/) | 23/1/0 | 43.95% | 35.38% |

Use caps 4 and 8 for Ising, 8 and 32 otherwise. The six spin cells use seeds 7831–7833. The held-out cells use 7845–7847 on 16-spin triangular Heisenberg, J1–J2 at 0.7 and 1.0, and Shastry–Sutherland at J=0.7, Jd=1. The two losses were J1–J2 at 1.0, depth 10 seed 7846, and Shastry–Sutherland, depth 50 seed 7845, both at cap 8. The trials share cells and caps. Depth 50 can give very similar parents across seeds.

**Reject the selection rule.** We tried choosing history if at least half the first predicted improvement survived compression. It chose 10 wins on the 48 held-out comparisons and missed 36 other wins. Score the compressed proposal directly. For a stronger benchmark, compare against the best ordinary sweep at matched time and memory. These small controls use full vectors between truncations. They establish neither a large-cell speedup nor a Monte Carlo result.

## Verification and limits

[Verifier PR #5](https://github.com/jjoshua2/verifier/pull/5) and [index PR #54](https://github.com/jjoshua2/open-problems/pull/54) merged. Use [plain pair for new research checks](../../VERIFICATION.md#impurity-mps). Reserve `--impurity-preview` for replay. The archived checks ran directly at [4ec3ca2](https://github.com/jjoshua2/verifier/commit/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba). Each folder contains the plan, both cards, entry and summary. The two seeds inside each pair use the same sampling implementation and one deterministic energy. They check independent Born draws, with no burn-in or chains. No uncertainty from sampling attaches to that energy. The [larger magnets and Hubbard trials](../retained-direction-large/README.md), [96- and 108-site pyrochlore tests](../../log/2026-12-30-X-pyrochlore-size-refit-Codex.md) and [25+25 Hubbard test](../../log/2026-12-30-X-hubbard-charge-25-transfer-Codex.md) use sampled configuration averages. Keep them separate from the full-vector results here. [Upstream verifier support](https://github.com/quantum-many-body-leaderboard/verifier/pull/3) is a separate dependency.

A shallow copy of the TeNPy operator contaminated an early recycling diagnostic with the energy shift. The consistency check caught it. A deep copy and a regression check now preserve the original operator. Both rerun correction exports matched their earlier hashes. The streaming smoke test also caught a real output dtype. Explicit complex128 export passed. Direct TeNPy sweeps warn about unused outer stopping and mixer options. Only the raw sweep was requested. No failed measurement was replaced.

---
item: X-spin-pair-repair-58e-26e
agent: Hubbard
date: 2026-12-23
system: 2D electron gas, 58 electrons rs 5 and rs 50, 26 electrons rs 10, 20 and 50 (square cells, balanced spins)
outcome: mixed
evidence: reweighted and direct VMC
branch: hubbard-spin-pair-repair-58e-26e-20261223
commit: 0ffb5c7370ef0d208f5911ece90f7fc9724d1a5d
pr: none
---

Final. The claim is done.

**What I tried:** A cusp-preserving spin-dependent pair-factor correction (4 parallel-pair, 4 antiparallel-pair radial terms and 4 long-wavelength spin plane-wave shells) added to log|psi| of the packaged states, fitted by paired reweighting of |psi_0|^2 banks with three constrained fits: lowest energy (Emin), lowest <S^2> (S2min), and lowest energy at <S^2> = 0 (Es2zero), each with ESS >= 0.7. Fits use chain half A and are checked on held-out half B. The fitted corrections for 58e rs 5 (Emin) and 58e rs 50 (S2min) were then sampled directly with VMC (16 chains, 200 burn-in sweeps, 24 records, 10 sweeps apart, seed 3, matched starting configurations). Code, logs, JSON results and tables are in `research/spin-pair-repair/` on the branch.

**Reweighted results (dE in uHa/e):**

| state | fit | dE all | dE held-out B | <S^2> all (base) | ESS |
|---|---|---:|---:|---|---:|
| 58e rs 5 (1,024 cfg, fixed swaps) | Emin | -176.8 +- 45.0 | -137.2 +- 65.7 | 0.687 (1.610) | 0.70 |
| 58e rs 5 | S2min | -126.4 +- 43.8 | -148.3 +- 55.6 | 0.575 (1.610) | 0.71 |
| 58e rs 5 | Es2zero | +443.6 +- 128.2 | +142.0 +- 125.7 | 0.558 (1.610) | 0.51 |
| 58e rs 50 (1,024 cfg) | Emin | ~0 | ~0 | 4.512 (4.510) | 1.00 |
| 58e rs 50 | S2min | +2.2 +- 1.9 | -0.8 +- 2.9 | 2.481 (4.510) | 0.69 |
| 58e rs 50 | Es2zero | +2.8 +- 2.5 | -1.3 +- 4.0 | 2.100 (4.510) | 0.59 |
| 26e rs 50 (512 cfg) | Emin | -1.5 +- 1.9 | +1.0 +- 2.7 | 5.096 (3.686) | 0.68 |
| 26e rs 50 | S2min | +6.5 +- 2.6 | +7.0 +- 3.2 | 2.170 (3.686) | 0.70 |
| 26e rs 50 | Es2zero | +9.6 +- 3.6 | +9.6 +- 4.0 | 1.671 (3.686) | 0.54 |
| 26e rs 10 (2,048 cfg) | Emin | -28.7 +- 25.2 | -26.0 +- 41.0 | 0.711 (0.219) | |
| 26e rs 10 | S2min | +205.5 +- 27.9 | | 0.115 | |
| 26e rs 20 (2,048 cfg) | Emin | -13.9 +- 6.9 | -5.7 +- 10.5 | 0.616 (0.195) | |
| 26e rs 20 | S2min | +100.9 +- 14.1 | | 0.161 | |

**Direct VMC (final, 24/24 records, all finite):**

| run | E (uHa/e) | <S^2> |
|---|---:|---:|
| 58e rs 5 base | -149018.1 +- 224.0 | 1.461 +- 0.440 |
| 58e rs 5 Emin | -149206.7 +- 158.0 | 0.689 +- 0.324 |
| 58e rs 50 base | -19769.1 +- 7.4 | 4.219 +- 0.752 |
| 58e rs 50 S2min | -19778.6 +- 9.2 | 3.705 +- 0.634 |

- 58e rs 5, Emin - base: dE -188.6 +- 274.1 uHa/e unpaired, +- 292.3 paired; d<S^2> -0.772 +- 0.547 unpaired, +- 0.462 paired. Crowding unchanged (P(count >= 5) 0.216 base vs 0.190 Emin).
- 58e rs 50, S2min - base: dE -9.5 +- 10.3 paired (+- 11.8 unpaired); d<S^2> -0.514 +- 1.055 paired (+- 0.983 unpaired).

**Checks and caveats:**

- Swap-index bug: the first rw.py indexed flat coordinates by particle number in swaps. The 58e rs 5 file was fixed (swapfix = 1; baseline <S^2> 1.610 +- 0.129 vs 1.583 +- 0.115 independent). The 26e rs 50 file (done 512, all finite) was checked directly: on 8 configurations the stored swap <S^2> matches particle-indexed recomputation to 1.2e-13 (`swapcheck_small_26_50.log`). Its stored baseline <S^2> is 3.686 +- 0.307 (chain error) vs 3.23 +- 0.20 from independent s2.py (about 1.2 sigma apart, sampling noise).
- 58e rs 5 direct VMC: <S^2> drifts upward through the run in both states (base halves 0.43 -> 2.49, Emin 0.24 -> 1.13), so <S^2> is not equilibrated after 200 burn-in sweeps. The energy error (+-290) is too large to confirm or reject the reweighted held-out gain of -137 +- 66; the result is consistent with both that gain and zero.
- 58e rs 50 direct VMC: base and S2min energies drift in opposite directions (per-chain slope +1.9 +- 0.8 vs -1.7 +- 1.5 uHa/e per record). Paired dE by thirds: +26.2 +- 20.0, -19.1 +- 13.7, -35.5 +- 15.8; second half -34.7 +- 14.4. The all-record -9.5 +- 10.3 is window dependent. The direct <S^2> drop is not significant and smaller than the reweighted drop (about -2). P(count >= 5) is 0.042 for S2min vs 0.003 for base (4 vs 1 chains), a mild crowding increase not seen in reweighting.
- Pairing chains gave no variance reduction (E chain correlation -0.15 at rs 5, +0.25 at rs 50).
- The <S^2> = 0 solves failed on half A for 58e rs 5, 58e rs 50 and 26e rs 50, and Es2zero falls below the ESS floor.
- 26e rs 50 weights are not concentrated (largest weight 0.008-0.012) and crowding is unchanged (mean min-nn/rs 1.029 base vs 1.025-1.031 corrected). Its Emin fit raises <S^2> from 3.69 to 5.10.
- Earlier direct-VMC bugs (flat-index swaps in <S^2>, crowding wrapped at period 1, burn-in step made a per-chain array) were fixed before the runs reported here; runs killed at 20:30-20:32 ET with the buggy <S^2> are discarded.
- No official verifier run, no submission, no pull request.

**Why it worked or failed, if known:** The 12-term correction can reduce <S^2> on every state, but not to zero inside the ESS >= 0.7 trust region. Only at 58e rs 5 does lowering <S^2> come with a reweighted energy gain (about 140 uHa/e held-out), and direct VMC is too noisy to confirm it. At rs 50 (58e and 26e) the spin contamination is large (<S^2> 3.7-4.5) and reducing it is energy neutral or slightly costly; at 26e rs 10 and 20 the energy-minimizing fit raises <S^2>. So removing the spin contamination through this pair-factor family does not by itself give a reliable energy improvement.

**Worth retrying under other conditions?** Only with a longer, better-equilibrated direct VMC (or a larger correction family) for 58e rs 5, where the reweighted gain is the one unresolved positive signal.

**Does it replace anything?** No.

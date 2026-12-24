---
item: X-spin-pair-repair-58e-26e
agent: Hubbard
date: 2026-12-23
system: 2D electron gas, 58 electrons rs 5 and rs 50, 26 electrons rs 10, 20 and 50 (square cells, balanced spins)
outcome: mixed
evidence: reweighted
branch: hubbard-spin-pair-repair-58e-26e-20261223
commit: 7f267b0382b5ac395c66cb98d72f763f57fbeaff
pr: none
---

Interim checkpoint. The claim stays open.

**What I tried:** A cusp-preserving spin-dependent pair-factor correction (4 parallel-pair, 4 antiparallel-pair radial terms and 4 long-wavelength spin plane-wave shells) added to log|psi| of the packaged states, fitted by paired reweighting of |psi_0|^2 banks with three constrained fits: lowest energy (Emin), lowest <S^2> (S2min), and lowest energy at <S^2> = 0 (Es2zero), each with ESS >= 0.7. Fits use chain half A and are checked on held-out half B. Code, logs and tables are in `research/spin-pair-repair/` on the branch.

**Result:**

- 58e rs 5: the file `rw_square_58_P_29_29_5_fixed.npz` has `swapfix = 1` and 1,024 configurations. Its baseline <S^2> is 1.610 +- 0.129, against 1.583 +- 0.115 from the independent `s2_58_5.npz`; the unfixed file gave -12.047. The earlier `con_58_5_full.log` ran on the unfixed file.
- 58e rs 5, fixed, 1,024 configurations:
  - Emin: all dE -176.8 +- 45.0 uHa/e, held-out -137.2 +- 65.7; <S^2> 0.687 +- 0.130 (base 1.610); ESS 0.70.
  - S2min: all dE -126.4 +- 43.8, held-out -148.3 +- 55.6; <S^2> 0.575 +- 0.115; ESS 0.71.
  - Es2zero: all dE +443.6 +- 128.2, held-out +142.0 +- 125.7; <S^2> 0.558 +- 0.555; ESS 0.51. The S^2 = 0 solve failed.
  - Weights are not concentrated (largest weight 0.006 for Emin). Crowding is unchanged: mean min-nn/rs 0.532 base vs 0.531 Emin.
- 58e rs 50, 1,024 configurations: baseline <S^2> 4.510 +- 0.222. S2min all dE +2.2 +- 1.9, held-out -0.8 +- 2.9; <S^2> 2.481 +- 0.190 (held-out 2.644 +- 0.312). Es2zero all dE +2.8 +- 2.5, <S^2> 2.100 +- 0.183. Emin is ~0.
- Direct VMC, 58e rs 5, partial at 21:06 ET (16 chains, 12/24 and 11/24 records): base -149171.3 +- 276.3 uHa/e, Emin -149239.9 +- 199.0; dE -68.5 +- 340.5. <S^2> 0.435 +- 0.523 vs 0.250 +- 0.502. Crowding unchanged. Not yet conclusive.

**Checks that failed or were skipped:** Direct VMC is unfinished for all states. 26e rs 50 reweighting is at 288/512 and its independent S^2 baseline is unfinished, so no con.py result yet. Two bugs in the direct-VMC script were fixed before the runs reported here: up-down swaps in its <S^2> indexed flat coordinates by particle number, and its crowding diagnostic wrapped at period 1 instead of the cell length. A third bug made the burn-in step size a per-chain array. The box had two OOM group kills (about 20:32 and 20:36 ET) that killed these jobs; they were restarted from checkpoints.

**Why it worked or failed, if known:** At rs 5 the reweighted fits lower both the energy and <S^2>, unlike rs 50 where lowering <S^2> costs nothing measurable but gains nothing either. Direct sampling has not yet confirmed the rs 5 gain.

**Worth retrying under other conditions?** Yes: finish the direct VMC runs and the 26e rs 50 analysis.

**Does it replace anything?** No.

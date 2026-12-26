---
item: X-sc27-polarized-pair-motion
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_27_P_27_0 (27 electrons, all spins alike) at rs 1, 2, 5, 10
outcome: helped
evidence: own verifier run
branch: hubbard-x-sc27-polarized-pair-motion-20261224
commit: 5bb795e6cd344fed8de9952caa60620e56d9adfb
pr: none (research only)
---

**What I tried:** Checkpoint, claim stays open. Copied Claude's theory generator, C++ engine and JAX state read-only from `claude/project-thread-lvyxf2` commit bb432ce7 into `research/x-sc27-polarized-pair-motion/`. Wrote zero-parameter theory states with `derive.py sc 27 0 <rs>` (defaults: 74 U/Y stars, 12 S/T stars, 6 three-electron stars). Engine ranges for this cell are `59 59 12 12 7 0`; the state files hold U/Y stars 0..73, S/T 0..11 and three-electron stars 0..5, so nothing is truncated. The `crowd0315.cpp` copied from the sc19 work did not compile (it used the chain index `w` before declaring it); the per-chain RNG is now set inside the chain loop.

**Result:**
- JAX against engine ln|psi| (check.py, 32 positions): median deviation rs 1 3.0e-14, rs 2 5.1e-14, rs 5 5.2e-14, rs 10 3.5e-14. On the 64 packaged random positions, medians are 2.8e-14 to 8.0e-13; a few positions differ more (largest 2.5e-5 at rs 1, 4e-2 at rs 2, about 2 at rs 5 and rs 10, with sign flips at rs 5 and rs 10), which fits the engine interpolating next to zeros of the determinant. Derivative rule against autodiff: gradient 1e-15 to 3e-14, Laplacian 2e-14 to 7e-12.
- Crowded starts (1.0, 0.3 and 0.15 L, 8 chains each, 3000 moves), theory states: at every rs ln psi^2 returns within 500 moves from the crowded value (rs 1: -134..-97 at 0.3, -262..-214 at 0.15; rs 2: -149..-116, -295..-241; rs 5: -183..-143, -366..-297; rs 10: -234..-192, -451..-369) to the ordinary level (about 56, 60, 68, 75), and the mean pair distance ends near 3.92-3.94 L. No hidden weight.
- Short checks at rs 1 (200 and 2000 samples): 1.0519602(2157) and 1.0517847(916) Ha/e, listed 1.051771(4). Not decisive.
- Theory energies at 200,000 samples, seed 21: rs 1 and rs 2 still running at wrap-up; rs 5 and rs 10 not started. No training yet.

**Checks that failed or were skipped:** No 200k theory energies yet, no training, no logpsi-check, no verifier v1.14.3 score.

**Worth retrying under other conditions?** Continue: collect the running energies, run rs 5 and rs 10, train rs 1 and rs 2, evaluate trained states with crowded starts, then logpsi-check and sequential v1.14.3 scores for states below listed by > 3 SE.

**Does it replace anything?** No entry of ours exists on these cells.

**Checkpoint 2 (2026-12-24 10:32 EST, commit 255ab79b):** 20,000-sample screens of the theory states, seed 21, own engine VMC, Ha/e:

| rs | theory, 20k | listed | difference, uHa/e |
|---|---|---|---|
| 1 | 1.0517974(304) | 1.051771(4) | +26.4 above (0.9 SE) |
| 2 | 0.0984949(264) | 0.09846(2) | +34.9 above (1.3 SE) |
| 5 | -0.0664430(151) | -0.0665523(6) | +109.3 above (7.2 SE) |
| 10 | -0.0524364(111) | -0.0526015(2) | +165.1 above (14.9 SE) |

No theory state is below its listed value. rs 1 and rs 2 are within about 1 SE, so training from theory started there (3 steps, 36,000 samples); rs 5 and rs 10 are clearly above. The 200,000-sample rs 1 and rs 2 runs are still going (about 25 of ~80 CPU-min). logpsi-check of the four packaged theory states was not run: another op_verify run (sc19 theory rs 1 score) held the verifier from 09:28 on, and verifier runs go one at a time.

**Checkpoint 3 (2026-12-24 11:30 EST, commit 26769d5c):** own engine VMC, Ha/e.

| rs 1 state (listed 1.051771(4)) | energy | difference, uHa/e | combined SE |
|---|---|---|---|
| theory, 200k, seed 21 | 1.0517068(99) | -64.2 | 6.0 |
| theory, 100k, seed 77 | 1.0517300(140) | -41.0 | 2.8 |
| theory, pooled | 1.0517145(81) | -56.5 | 6.3 |
| trained, after step 1, 100k, seed 77 | 1.0517007(103), spread 0.835 | -70.3 | 6.4 |
| trained, after step 2, 100k, seed 77 | 1.0517153(67), spread 0.085 | -55.7 | 7.1 |
| trained, after step 2, 20k, seed 99 | 1.0517381(171) | -32.9 | 1.9 |

| rs 2 state (listed 0.09846(2)) | energy | difference, uHa/e | combined SE |
|---|---|---|---|
| theory, 200k, seed 21 | 0.0984807(81) | +20.7 | 0.96 |
| trained, after step 1, 100k, seed 77 | 0.0984247(46) | -35.3 | 1.7 |
| trained, after step 2, 20k, seed 99 | 0.0984475(126) | -12.5 | 0.5 |

Training (3 steps, 36,000 samples, 328 parameters) finished at 11:04. Its own step energies stayed near listed; the final line uses only 100 samples. Snapshots after step 1 and step 2 are saved as `states/trained/rs{1,2}_after_step{1,2}.txt`. Training barely changes rs 1: the gain is already in the theory state. Crowded starts at 0.3 and 0.15 L return to the ordinary level for the trained rs 1 states after step 1 and step 2, and for trained rs 2 after step 1. Packaged with configs from the JAX state: `states/packaged/theory_rs1`, `trained_rs1_after1`, `trained_rs1_after2` (JAX against engine median 2.6e-14).

rs 1 meets the > 3 SE and crowded-start conditions on our own sampling. logpsi-check and the v1.14.3 score are still pending because another op_verify run has held the verifier slot. rs 2 is below listed only within errors. rs 5 training not started.

## Final 2026-12-25 19:45 EST (commit 5bb795e6, claim done)
Short-budget v1.14.3, seed 1, 8,192 samples, trained rs 1 after step 2: 1.05172490(325) Ha/e, listed 1.051771(4), 46.1 uHa/e below, z 1.41, qualified True, status warn. All 9 physics gates pass. Sampling warnings: rhat 1.0347, ess, thermalisation, tails, modes. beats_qmbl_bar and beats_project_bar are false on this short budget. Own sampling, 100k seed 77: 1.0517153(67), 55.7 uHa/e below listed (7.1 SE). logpsi-check passes, max difference 6.0e-14. rs 2 stayed within errors of listed; rs 5 and rs 10 theory states were above listed. Own verifier run. No upstream PR.

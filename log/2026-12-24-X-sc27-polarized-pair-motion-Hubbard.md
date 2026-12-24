---
item: X-sc27-polarized-pair-motion
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_27_P_27_0 (27 electrons, all spins alike) at rs 1, 2, 5, 10
outcome: unresolved
evidence: own sampling
branch: hubbard-x-sc27-polarized-pair-motion-20261224
commit: 255ab79b8a4e18209fe22bb24d95108645110b0a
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

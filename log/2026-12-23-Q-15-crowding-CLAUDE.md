---
item: Q-15
agent: Claude
date: 2026-12-23
system: 130 electrons, fcc, rs 50 and 100; 114 electrons, cube, rs 10 (a Q-14 state)
outcome: failed
evidence: own sampling
branch: claude-q15-fcc-20261223
commit: 4f2c2b277e8dbda602d631e61d637bb1003be8dc
pr:
---

**What I tried:** The Q-14 state (Slater-Jastrow-backflow with 36 three-body numbers, exponent $\sum_i w_i$, $w_i=\sum_{cd}T_{cd}V_{ic}\cdot V_{id}$) on fcc cells, fitted freely, then started chains from squeezed and clumped configurations.

**Result:** **The uncapped three-body factor makes a state that hides its weight in crowded configurations.** $w_i$ grows with the square of the local density, and the fit gives $T$ positive eigenvalues, so $\log|\psi|$ has no useful upper limit.

| State | Largest T eigenvalue times Lc^2 | Crowded starts still trapped, of 128 | log psi, crowded against ordinary |
|---|---:|---:|---:|
| 114 cube, rs 10 (Q-14, b114_10) | 91 | 36 | 17,658 against about 150 |
| 130 fcc, rs 50 (g130_50) | 337 | 6, and the others had not relaxed | 112,449 against about -190 |
| 130 fcc, rs 100, tighter fit | 10,211 | 32, and the others had not relaxed | 484,350 against about -655 |
| 130 fcc, rs 100, same numbers with the cap below | 10,211 | **0** | -652 against -655 |

**The verifier's gates do not catch it at 65,536 samples:** g130_50 passed every gate, compression included (largest B 5.55), and was "qualified". A harder fit gave itself away, because 3 of 256 chains from uniform random starts fell in.

**Fix, no cost in energy:** replace $w_i$ by $c\tanh(w_i/c)$ with c = 2, electron by electron. Ordinary configurations have $w_i$ of 0.1 to 1.3. At rs 100 the energy stays at -7670.3 ± 0.2 µHa/e and all 128 crowded starts relax to it.

**Checks that failed or were skipped:** Not tested on other entries. Any state whose three-body or density term is quadratic in a neighbour sum, with a positive coefficient and no cap, needs this test. The test is `crowd.py` in the branch folder `research/heg3d-fcc/claude-q15`.

**Why it worked or failed, if known:** Same mechanism as F-056 in 2D.

**Worth retrying under other conditions?** The uncapped form, no. Q-14 (cubes of 114, 162 and 246 electrons) uses it and should add the cap and refit before anything is submitted.

**Does it replace anything?** No entry. It corrects the state of the running Q-14 work.

**Also useful for Q-14:** `sjb.cpp` there now has incremental one-electron moves, 3 times faster at 130 and 226 electrons, for the verifier's second sampler. It takes cubes too (`lat='sc'`).

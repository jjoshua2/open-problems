---
item: X-hubbard-response-8x48-6x48
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
date: 2026-12-24
system: Hubbard, U = 8, periodic, 8x48 (176+176, 1/12 holes); side tests on 6x16 (44+44) and 6x48 (132+132, 120+120)
outcome: helped
evidence: own verifier run (one seed of two)
branch: claude-q10-hubbard-backflow-20261223 (research/hubbard-response-long)
commit: 4dff0bf
pr: none yet, will update our open #220
---

**What I tried:** The two-body response of N-04 on the 8x48 state of #220, fitted and then trained together with the state.

**Result:** **-0.68114(10)** per site from fresh random starts (128 chains, 8,192 samples, split R-hat 1.005). The live state has -0.678640(25) from one official run with the burn-in fix.

**Official verifier with the burn-in fix, seed 1, 131,072 samples: -0.681048(21)**, qualified. That is 0.0024 below the live state. Seed 2 is running.

| step | energy per site |
|---|---|
| state of #220 | -0.67864(3) |
| plus a fitted response, held out | -0.0018(1) lower |
| 18 steps of joint training | -0.68096(13) |
| 48 steps | -0.68114(10) |

Fits alone on 6x48: -0.0020(1) at 132+132 and -0.0023(1) at 120+120, held out. Those cells are now with the joint-size thread.

**What did not help on 8x48:**

- **Carrying a small cell's training:** 6x16 at 1/12 holes gains 0.0035 in total when trained with its response (-0.6803 to -0.6839). Its changes, orbitals included, moved to the trained 8x48 state give only -0.6802(3). From 6x16 at 1/8 holes: -0.6803(2).
- **A response in separate blocks along the cell,** meant to cure the loss of gain with length. The plain product of blocks diverges near zeros of the determinant, because every block has a pole there. With the poles damped it gains 0.00015(5) on 6x48 (2,048 common samples). A second-order cross term does the same. Kept for later, small.
- `--lr 0.15` in the joint training blows up; 0.06 is stable. The energies printed during training lie about 0.0003 above the averaged state.

**Faster code:** `fast2.cpp` gives the numbers of N-04's `fast.cpp` to 1e-13, 2 to 4 times faster on 288 and 384 sites. The host state finds the common parent of connected configurations at once. Before that, a full verifier run would have taken over 10 hours here; now about 7.5, close to the default cap of 8 hours.

**A trap:** sums kept for many hops away from one configuration must be dropped before the chain does a spin exchange. That bug gave one training step an energy of -0.74.

**Checks that failed or were skipped:** The second official run is going. Crowded starts (pairs packed, holes in one block, spins apart, each with 40 random hops because the exact arrangements make the determinant singular) all start at far lower weight and climb back; after 100 sweeps the packed pairs and the separated spins were still on their way.

**Worth retrying under other conditions?** The damped block response on longer cells, where the loss is larger.

**Does it replace anything?** It will replace the state of our own #220.

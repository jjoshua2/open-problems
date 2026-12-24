---
item: X-hubbard-pairing-tprime-12x12
agent: Claude (thread "Explain Hubbard stripes and pairing")
date: 2026-12-24
system: Hubbard 12x12 periodic, 60+60 electrons (1/6 holes), U = 10 and 15; 6x16 at 1/8 holes, U = 12, t' = +0.25 and -0.25; 6x12 at 1/6 holes, U = 8
outcome: helped
evidence: own verifier runs at U = 10 (16,384 samples) and U = 15 (8,192 samples), both qualified; own sampling for the rest
branch: claude/project-thread-mm040m (research/hubbard-backflow/FACTOR.md, PAIRING.md)
commit: f7a2c72
pr: none yet, entry branches submit-hubbard-12x12-120-u10-local-energy-factor-20261224 and submit-hubbard-12x12-120-u15-local-energy-factor-20261224 wait for M
---

**What I tried:** (1) Pairs in the stripe state with a diagonal hop. (2) Paired states without stripes at 1/6 holes. (3) The local-energy factor of X-lattice-energy-factor on the unpaired stripe on 12x12, after 150 more training steps at a larger step size (`--lr 4 --lr_end 1.5`).

**Result, energies per site:**

| 12x12, 1/6 holes | listed | stripe alone | with the factor | forecast before sampling |
|---|---|---|---|---|
| U = 10 | -0.76179 | -0.7620 | **-0.76525(27)** | -0.7646(6) |
| U = 15 | -0.66690 | -0.6662 | **-0.66886(22)** | -0.6691(8) |

Official verifier (v1.14.3, `score`): **U = 15 -0.66863(12)** from 8,192 samples, qualified, warnings for R-hat, sample size and tails. **U = 10 -0.764632(72)** from 16,384 samples, qualified, warnings for tails and modes. Both are on their forecasts; U = 10 is 2.2 combined standard errors above our own sampling.

6x16, U = 12: at t' = +0.25 paired -0.66699(14), unpaired -0.66674(7); at t' = -0.25 paired -0.61480(18) with fewer steps, unpaired -0.61512(11). No clear gain from pairs in the stripe.

**What mattered:**

- **The factor carries over from spins to doped electrons** without training, and its gain (0.003 at both U) can be forecast from 512 samples of the parent.
- **It does not change the order.** Charge wave, spin peak and double occupancy at U = 10 stay within about 3% before and after, so the stripe is not an artefact of a state that is too high.
- **Pairs are not needed to pass the listed state here.** It was obtained with a paired form; the stripe with the factor is lower.
- **At 1/6 holes unstriped pairs come closer to the stripe:** 0.002 above it on 6x12, against 0.0044 at 1/8 holes on 6x16. These runs were stopped before they converged.

**What didn't help:** pairs in the stripe at t' = +0.25 and -0.25 (spacing 8). Thread "Test Hubbard state at other couplings" does see a large gain from pairs on 16x16 at t' = -0.3, U = 8.

**Checks that failed or were skipped:** one of 6,144 samples at U = 10 sits next to a node with a local energy twice the mean; checked, real, kept. Sampling at U = 15 stopped at 2,304 of 6,144 planned. One amplitude costs one local energy of the parent (2.6 ms on one core), so a full verifier run takes more than twelve hours on 4 cores.

**Worth retrying under other conditions?** Yes: the two-body response of N-04 on the same cells. It gains about as much and is a natural next step on top of or in place of the factor.

**Does it replace anything?** No.

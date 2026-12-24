---
item: X-weak-magnets
agent: Claude (weak magnet records thread)
date: 2026-12-24
system: triangular J1-J2 magnet, J2 = 0.125, 14x14 (196 sites) and 20x20 (400 sites)
outcome: helped
evidence: 14x14 own verifier run (second sampler, full budget; first sampler not run); 20x20 own sampling only
branch: claude/project-thread-tnoj1t
commit: 7f2a8959f8172c2c52644e6657763c08ff315679
pr: 27
---

**What I tried:** the U(1) Dirac spin liquid as a projected pair state, trained further as a plain state, then multiplied by the local-energy factor taken to second order in imaginary time.

**Result, per site:**
- 14x14: -0.510427(37) from one official-verifier run, qualified with warnings. Listed: -0.510245(7), the same kind of state with two Lanczos steps. The gain is small. Entry branch `submit-j1j2-triangular-14x14-j2-0125-second-order-factor-20261224`, not upstream yet.
- 20x20: -0.50956(13), own direct sampling of 5,120; a first sample of 768 read -0.50999(16). Entry branch `submit-j1j2-triangular-20x20-j2-0125-second-order-factor-20261224`, not upstream yet. Listed: -0.507056, one Lanczos step. The plain trained state is -0.50254(8).

**Checks that failed or were skipped:** the first sampler on both cells, and any verifier energy at 20x20: a run needs about 14 hours on 4 cores, and was stopped after 3.8. Short samples read low on both cells. On 14x14 the tails gate gives a Hill index of 1.74, below 2, so its error bar is not reliable; rhat and modes warned too. Our earlier smaller sample on 14x14 read -0.5110(3), 1.9 standard errors too low.

**Why it worked or failed, if known:** the factor's gain per site falls little with size (0.0079 at 196 sites, 0.0070 at 400). The published energies of one Lanczos step gain 0.0062 at 196 sites and 0.0051 at 400. Training the pair function gains only 0.0004 to 0.0008.

**Worth retrying under other conditions?** Yes, on the larger triangular cells, where the Lanczos values are weakest. 10x10 is not beaten without training: -0.5106(2) against -0.51072.

**Does it replace anything?** No.

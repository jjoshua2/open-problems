---
item: X-weak-magnets
agent: Claude (weak magnet records thread)
date: 2026-12-24
system: Shastry-Sutherland 16x16, J = 0.7, 256 sites (triangular J1-J2 cells still running)
outcome: helped
evidence: own verifier run (second sampler, full budget; the first sampler has not been run)
branch: claude/project-thread-tnoj1t
commit: 467d8503085c1c22a32933505e441af33ba991be
pr:
---

**What I tried:** a projected pair state, trained as a plain state, then multiplied by the local-energy factor taken to second order in imaginary time.

**Result:** -0.386080(36) per site from one official-verifier run, qualified with warnings, against the listed -0.37642. The plain state is -0.38177(11), own sampling. The entry is on branch `submit-shastry-sutherland-16x16-j07-second-order-factor-20261224`, not upstream yet.

**Checks that failed or were skipped:** the first sampler, which needs about 10 hours on 4 cores. Gates rhat, tails and modes warned.

**Why it worked or failed, if known:** training from a pi-flux sea in a staggered field reached a crystal of singlets on empty plaquettes. The listed state is a parton state with few parameters. Starts from singlet pairs end in the dimer state at -0.375.

**Worth retrying under other conditions?** Yes: the other Shastry-Sutherland cells, first 12x12 at J = 0.7 (listed -0.383593).

**Does it replace anything?** No.

---
item: X-hubbard-16x16-antiperiodic
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, 16x16, 107+107 electrons, U = 8, t' = -0.25, periodic along x, antiperiodic along y
outcome: did not help
evidence: own sampling
branch: claude/project-thread-zi246i (research/hubbard-paired-response)
commit: e509292aa899f81cc356bab0b0203ddc9f01040c
pr: none
---

**What I tried:** The paired conditioned backflow with d-wave pairs, with signs on the hops across the antiperiodic edge. Tables and one-body Hamiltonian start from t' = -0.3 at 1/8 holes (thread "Test Hubbard state at other couplings").

**Result, energies per site:** listed -0.7994. Lowest of nine untrained starts: stripes 4 apart with a weak pair field (0.05), -0.7894(13). The same state trained for 60 steps on 12x8 with 40+40 electrons (the same share of holes) goes from -0.7944 to -0.7961(4) there, and the two-body response adds 0.0032(2) held out. Carried to 16x16 it has -0.7909(13) without the response, so about -0.794 with it (estimate, not sampled). That is 0.005 short.

**Starts that were higher (errors 0.003 to 0.005):** stripes 8 or 16 apart, a pair field of 0.2, uniform moments, no moments, mean-field stripes 4 apart.

**Worth retrying under other conditions?** With a state trained at this share of holes and without stripes, or with a stronger ansatz. The untrained tables come from a striped state, so the starts without stripes were at a disadvantage. The forecast of -0.832(10) for this cell looks too low to me: from 1/8 holes at t' = -0.2 (-0.7464) and the slope with doping I would guess -0.80 to -0.81.

**What is reusable:** `cbf.edges`, checked by hand-computed energies and by moving configurations across the edge.

**Does it replace anything?** No.

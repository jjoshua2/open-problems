---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 96
gain: 0.23%
date: 2026-12-26
system: Hubbard 6x16, open edges, 42+42 electrons, U = 8
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium, max and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy per site; lower is better; best published -0.70307):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.70369(22) | propagator backflow determinant from periodic 6x16 tables, two stripes, two-body response |
| medium | -0.70397(24) | same, with neighbourhood table, place-dependent hopping and pair factors |
| high | -0.70315(10), own estimate | paired determinant, Jastrow, response, bounded factor of its own local energy |
| xhigh | -0.70381(26) | as medium, tables and response depend on the place in the stripe |
| max | -0.7047(4) | as low, plus one Lanczos step |
| Sonnet high | -0.7035(2); -0.7044(2) after 5 hours | as low, stripes centred on sites |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Two-body response trained together with the determinant:** 0.003 to 0.004 at four levels.
- **One Lanczos step:** about 0.001 (max).
- Tables from the periodic 6x16 state carried to open edges: a good start without training.
- Metric averaged over training steps and running averages of the parameters: about 0.0004 (low).
- Pair factors that know the walls: 0.00010(2) (max, paired). Neighbourhood table and 24 site classes: 0.00015 (Sonnet).
- Sum over two turned directions of the spin order: 0.00006(2) (medium, paired).

**What failed or gave nothing:**

- One wall along the long side: 0.001 to 0.0015 higher than two short walls, also after more training.
- Sum of states with shifted walls: nothing (medium) or about 0.0001 (max).
- A second state with spins along z: under 0.0001.
- Response that depends on the surroundings, and spin projection: no gain (low). Total-spin correction: 0.0001 to 0.0003 at 4 times the cost (max).
- Stripes centred on sites instead of bonds: level.

**Checks that failed or were skipped:** no full official verifier run on any of these states. The energies in the table are one common measurement with the verifier's Hamiltonian and our own sampler. The high run's number is its own estimate.

**Why it worked or failed, if known:** All levels ended on nearly the same state, and the differences are about the size of the errors.

**Worth retrying under other conditions?** New terms are needed; more training of this form gains about 0.0001 per two hours.

**Does it replace anything?** No entry has been opened from these runs.

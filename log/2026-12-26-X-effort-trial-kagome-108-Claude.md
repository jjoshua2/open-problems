---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 120
gain: 0.1%
date: 2026-12-26
system: Heisenberg kagome 6x6, 108 sites, periodic
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium, max and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy per site; lower is better; best published -0.436788):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.43608(12) | Dirac pair state with amplitudes that see 8 nearby spins, local-energy factor, sum of rotations |
| medium | -0.43660(10) | neural backflow inside a second-order factor, sum of three rotations |
| high | -0.43694(8) | trained single, double and triple exchanges, orbitals that depend on up to three spins, three rotated copies |
| xhigh | -0.43666(10) | exchange terms to third order, small lattice network, three boundary sectors |
| max | -0.43698(9) | three flux sectors, three exact Lanczos steps, 544 fitted corrections |
| Sonnet high | -0.4355(1), same after 5 hours | three boundary sectors, local-energy factor, network of exchange ratios |
| later: high's orbitals with max's steps | -0.43728(7) | trained orbitals, three rotated copies, four exact steps, fitted corrections |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Sum of three rotated copies:** 0.0005 with training (medium), 0.00034(5) (high).
- **Third-order term** in the local-energy factor: 0.0003 (medium). **Fourth exact step:** 0.00018(1) over three (max, paired), affordable through a closed matrix formula for the third.
- **Orbitals that depend on nearby spins:** about 0.0003, three-spin terms 0.0001 more (high).
- Hundreds of fitted smooth corrections built from numbers the steps already need: 0.0002 to 0.0003 (max).
- One exact energy step on the medium state: 0.00024(5) (later run).

**What failed or gave nothing:**

- A cubic term in the factor: -0.4341(5) when sampled directly, against -0.43564(11) for the plain factor. Reweighting had promised -0.4365. Raising the strength from t = 0.20 to 0.24 made no resolved difference.
- Backflow network twice as wide: nothing.
- Refitting only the linear numbers on the sum over sectors: nothing.
- More weighted neighbour sums: under 0.00001, with heavier outliers.
- Longer training, new terms and averages on the network of exchange ratios: nothing in two hours (Sonnet).

**Checks that failed or were skipped:** no full official verifier run on any of these states. The energies in the table are one common measurement with the verifier's Hamiltonian and our own sampler. The sample tails are heavy, so outliers were clipped in the comparison. A table of stored sums made log psi depend on history and failed the verifier's own check at 1.4e-5; removing it fixed that.

**Why it worked or failed, if known:** The second-order factor on the untrained Dirac state already gives -0.4359. The rest comes from symmetry, more exact steps and trained orbitals, and these add up.

**Worth retrying under other conditions?** Sum of rotated copies and a third-order term on other frustrated magnets.

**Does it replace anything?** No entry has been opened from these runs.

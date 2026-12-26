---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 88
gain: 0.52%
date: 2026-12-26
system: J1-J2 square 8x8, periodic, J2 = 0.6
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy per site; lower is better; best published -0.481606):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.48255(20) | 32 pair determinants whose entries are shifted by a symmetric network |
| medium | -0.48233(11) | public 10x10 transformer carried to 8x8, averaged over 4 shifts |
| high | -0.48114(11) | same transformer, summed over 64 symmetries |
| xhigh | -0.48318(9) | pair determinant times a network with filters per sublattice, one energy step |
| max | -0.48413(8) | sum of two pair states over all 512 symmetries with a network factor, one Hamiltonian step |
| Sonnet high | -0.4811(1), same after 5 hours | residual network times a fixed stripe sign rule |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Singlet pair function with no imposed pattern** instead of a 4x4 one: 0.0012 to 0.0015 (max).
- **One Hamiltonian step:** 0.0022 on an early state, 0.0005 on a well-trained one (max), 0.0016 (xhigh).
- **Samples pulled towards configurations whose sign is undecided:** 0.0006 at once for the transformer (medium).
- Network inside the pair determinant (backflow): 0.0009 (low). A wider one and smaller steps: 0.0007 more.
- Network filters that differ between the four sublattices: about 0.0003 (xhigh).
- Mean of the last 30 parameter sets: 0.0002 (medium). The low run saw no gain from averaging.
- A sum of two trained states, and moving the second along what the step leaves: 0.0001 and 0.000009(4) (max).

**What failed or gave nothing:**

- Mixer network from scratch: -0.4485. A deep network on a fixed pair determinant: -0.4756, learns too slowly.
- Fixed stripe sign rule: stops near -0.4810. Mixing both stripe directions, a term that corrects signs, a new start and a looser cap on high local energies changed nothing.
- Doubled training rate for the transformer: worse.
- Flip and point-group averages on the transformer: no resolved gain (medium). Summing all 64 at each step (high) ended 0.0012 above the run that used 4.

**Checks that failed or were skipped:** no full official verifier run on any of these states. The energies in the table are one common measurement with the verifier's Hamiltonian and our own sampler.

**Why it worked or failed, if known:** States that start from singlet pairs carry the right signs from the beginning. Networks that must learn them, or that fix them by a rule, stop earlier.

**Worth retrying under other conditions?** The sampling trick and the free pair function are untested at other J2 and sizes. X-square-j1j2-second-order found no gain from 2x2 supercells at J2 = 0.4 to 0.55; here, at 0.6, patterned pairs were used by the two best runs.

**Does it replace anything?** No entry has been opened from these runs.

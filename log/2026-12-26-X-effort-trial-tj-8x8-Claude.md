---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 120
gain: 1.3%
date: 2026-12-26
system: t-J square 8x8, periodic, 25+25 electrons, J = 0.2
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium, max and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy per site; lower is better; best published -0.6855(13)):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.68734(40) | neural backflow d-wave pair determinant, averaged over 16 images |
| medium | -0.69324(19) | symmetric neural backflow, two orbital determinants, times 1 + up-down excitations |
| high | -0.68911(31) | symmetric pair determinant dressed by a network |
| xhigh | -0.69213(18) | symmetric backflow pair determinant, one hop step |
| max | -0.69253(20) | same with local one- and two-electron moves, one hop step |
| Sonnet high | -0.6895(3); -0.6901(3) after 5 hours | pair determinant with network backflow, 8-fold average |
| later: medium state plus one step (three runs) | -0.69437(13), -0.69435(14), -0.69435(11) | the medium run's state with one hop or energy step |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Factor 1 + sum of momentum-conserving excitations of one up and one down electron:** 0.004 at once on a network that had stopped at -0.6883 (medium). It was found by regressing the local energy of the trained state on candidate terms.
- **One step with the hopping part of H, or all of H:** 0.002 (xhigh), 0.0025 to 0.005 (max).
- **That step on top of the excitation factor:** 0.0012 to 0.0013 in three later runs, measured on common samples. It needs full precision in the network: half precision hid two thirds of the gain.
- Lattice symmetry and spin flip built into the network instead of averaged afterwards: 0.002 at about equal training, -0.6865 against -0.6845 (high).
- Parameter groups rescaled so that damping no longer freezes most directions: 0.0007 (high).
- Small natural-gradient steps with the metric averaged over 40,000 to 60,000 samples: 0.0005 to 0.001 (medium).
- A half-precision network pass for training only: twice the speed.

**What failed or gave nothing:**

- Without excitations or a step this form stops near -0.689 to -0.690. Wider networks (72 channels), deeper ones (8 layers), four determinants and more pair channels gained nothing (high). Four determinants plus smaller steps gave 0.0005(2) (Sonnet).
- d-wave pairs as the start: 0.0025 worse early on (medium), and level at the end also with a rotated copy (high).
- A second state from another random start: overlap 0.984, gain 0.00003.
- Like-spin pair excitations, two excitations at once, longer hops: nothing on top of the best state (later runs).
- Large training steps hid gains of 0.0004 in noise.

**Checks that failed or were skipped:** no full official verifier run on any of these states. The energies in the table are one common measurement with the verifier's Hamiltonian and our own sampler. Two of the three later runs had read the others' results.

**Why it worked or failed, if known:** The network determinant reaches its own limit within an hour. What is left is correlated motion of up and down electrons, which the excitation factor and the hop step supply.

**Worth retrying under other conditions?** Yes: the excitation factor plus one step on other t-J cells and other hole densities. The local-energy regression is a cheap test for any stalled state.

**Does it replace anything?** No entry has been opened from these runs.

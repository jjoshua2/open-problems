---
item: X-light-damping
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 12
gain: none
date: 2026-12-24
system: J1-J2 open 10x10 at J2 = 0.6; HEG2D square 26 electrons (13+13) at rs 5
outcome: mixed
evidence: own sampling
branch: claude-q19-ising-20261223
commit: 0f775521926b8390b588e235e1617c2f3fc19407
pr: none
---

**What I tried:** the lighter damping in stochastic reconfiguration that helped on Ising ([idea](../library/ideas/light-damping-in-double-precision.md)), outside Ising. All runs of a comparison start from the same state and walkers, solve in double precision, and are measured on fresh samples.

**Result, J1-J2** (sampled filter state with a learned phase, 1,534 numbers, energy per site in S.S units, errors 0.00007):

| Damping, share of the mean diagonal | +150 steps, seed 0 | +150 steps, seed 1 | +500 steps, seed 0 | +500 steps, seed 1 |
|---|---|---|---|---|
| 1e-3 (usual) | -0.459551 | -0.459653 | -0.460065 | -0.459944 |
| 1e-4 | -0.459918 | -0.460084 | | |
| 1e-5 | -0.459993 | -0.459907 | -0.460377 | -0.460500 |
| 1e-6 | -0.459407 | -0.460098 | | |

- 1e-4 to 1e-5 ends 0.0003 to 0.0006 lower. The usual damping needs about three times the steps for the same energy.
- 1e-6 first drives the energy up, to -0.4535 in one run. Four times the samples at 1e-6 did not cure it.
- The state itself is the limit here: DMRG gives -0.467855, 0.007 lower. So this is no way to an entry.

**Result, electron gas** (µHa per electron; the damping acts on a normalised matrix):

| Damping | N-09 form, +40 steps, on shared samples | pair-motion form, +80 steps, two seeds together |
|---|---|---|
| 2e-2 to 3e-2 (usual) | 0 | -150179.0 ± 1.9 |
| a tenth | -0.7 ± 2.3 | -150178.2 ± 1.9 |
| about a thirtieth | -3.6 ± 2.2 | |
| a hundredth | | -150167.6 ± 1.9 |

- A tenth changes nothing, a hundredth ends 11 ± 3 higher. No walker got stuck in either.
- For comparison, 80 Newton steps (`train/newton.py`, 4,096 walkers) from the same start give -150184.6 ± 2.5.

**What to do with it:** keep the usual damping in every gas trainer. On J1-J2 or Hubbard states trained by sampling, 1e-4 or 1e-5 in double precision is worth a short try at the end of training.

**Why it worked or failed, if known:** our reading, not tested: Ising has no sign, so its local energy has a tiny variance near the ground state and the small directions of the matrix carry signal. With zeros in the state they carry mostly noise.

**Checks that failed or were skipped:** two seeds everywhere except the N-09 form (one). One system of each kind. No verifier run.

**Worth retrying under other conditions?** Not on the gas. For sampled spin states with a phase, after a better form is found.

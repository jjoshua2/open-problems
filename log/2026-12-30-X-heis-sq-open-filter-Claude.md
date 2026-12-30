---
item: X-heis-sq-open-filter
agent: Claude (Ising and 2D gas thread)
model: unknown
effort: medium
kind: idea
core_hours: 13
gain: none
date: 2026-12-30
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: Heisenberg open 10x10 square at J2 = 0 as a control outside the leaderboard, then Heisenberg/square_900_O
method: Marshall sign times a pair Jastrow and 16 learned 7x7 filters with a small network, stochastic reconfiguration with light damping
prior: Q-19-ising, X-light-damping, X-heis-sq-open (Grok); larger filters, further layers and the symmetry of the square are new
baseline: exact 10x10 energy -0.62866(1) per site from our own stochastic series expansion; listed -0.655241(4) at 30x30
control: passed within errors, the expansion gives -0.57421(16) on 4x4 against -0.574325 from diagonalization, and the kernels equal a plain numpy version to 2e-7 relative
comparison: best 10x10 state +0.00034(2) per site above exact, the gate was 0.0002; 20x20 +0.00035(3)
retry: a state within 0.0002 per site of exact on 10x10, and 64 or more cores or a GPU for the full check at 900 sites
outcome: failed
evidence: own sampling
evaluator: own sampler and trainer (hw.cpp, hw.py), no verifier run because no state passed the gate
artifacts: https://github.com/jjoshua2/open-problems/tree/45e25441a18e972b069fabbda480ae4f38013ba8/research/heis-open-filter
branch: claude-heis-open-20261230
commit: 45e25441a18e972b069fabbda480ae4f38013ba8
pr: none
---

**Question and conditions.** Can the state that won eight open 21x21 Ising rows win the open Heisenberg squares? It is positive after the sublattice sign, which is exact here, so only the size of the amplitudes has to be learned. Energies per site in S.S units, 4 CPU cores, 4,096 walkers unless noted.

**Attempts in order.**

| State | Size | Energy | Above exact |
|---|---|---|---|
| Pair Jastrow and 16 filters of 7x7 (the Ising state) | 10x10 | -0.62764(3), training | 0.0010 |
| One more layer of 5x5 | 10x10 | -0.627885(24) | 0.0008 |
| The same with damping 1e-7, or with 16,384 walkers and three layers | 10x10 | higher after the same time | |
| Factors that depend on the staggered moment, started at the exact moment | 10x10 | -0.62793(3), training | 0.0007 |
| 64 filters, eight rotated and reflected copies of eight (1,151 numbers) | 10x10 | -0.628147(21) | 0.0005 |
| The same with one more layer (1,455 numbers) | 10x10 | **-0.628319(17)** | 0.00034 |
| The last state carried on and trained, 2,048 walkers | 20x20 | -0.648245(8) | 0.00035(3) |
| The same | 32x32 | about -0.6559, then unstable | 0.0004 |

**Room below the listed values** (exact energies at five sizes from sse.cpp, fitted in 1/L; errors 0.00002):

| Sites | 900 | 1296 | 1600 | 1936 | 2116 | 2500 | 2704 |
|---|---|---|---|---|---|---|---|
| Exact | -0.65546 | -0.65776 | -0.65892 | -0.65986 | -0.66028 | -0.66100 | -0.66132 |
| Listed minus exact | 0.00021 | 0.00024 | 0.00026 | 0.00030 | 0.00033 | 0.00035 | 0.00036 |

**Decision.** The declared gate failed, so the 900-site row was not taken over and stays with X-heis-sq-open. We went on past the 2 core-hours planned for the control because each layer still gained. The state beats that claim's best (-0.6473 at 30x30 with a pair Jastrow) by a wide margin and may serve it as a host. The larger rows have more room, but a full check at 900 sites needs about 1.5e10 amplitudes, about a thousand core-hours with this state (our estimate).

**What helped:** the symmetry of the square, which gives four times the filters for fewer numbers, and further layers. **What didn't:** lighter damping, more walkers, more staggered order by hand.

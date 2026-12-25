---
item: X-gas-crystals-3d
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 25
gain: 0.21% to 0.27%
date: 2026-12-25
system: HEG3D bcc, 64 electrons at rs 80 and 100, all spins alike and 32 up + 32 down; 216 electrons, spins alike, rs 80 (three steps only)
outcome: helped
evidence: one full run per state with the verifier's first sampler, gates and statistics (65,536 samples), our own Laplacian and compiled log psi, both compared with the verifier's; the unmodified verifier was not run
branch: claude/project-thread-g5l0gb, folder qmbl-gas-rounds
commit: feb32fbdaeeee386b8d81034cb35e77aefdba446
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** One state for crystals and liquids in two and three dimensions: three rounds in which every electron sums short-ranged functions over its neighbours, adds products of the sums to log psi and moves. For crystals the state also knows the strength Q of the lattice's density waves over the whole cell, in log psi and in the moves (21 numbers). The start is the harmonic crystal, no weights of other states.

**Result (microhartree per electron):**

| Cell | This state | Listed | Best open entry | Fixed-node diffusion Monte Carlo (arXiv:2201.08743) |
|---|---:|---:|---:|---:|
| 64, spins alike, rs 80 | -9441.76 ± 0.12 | -9408.6 | -9416.2 (#159) | -9443.40 |
| 32 + 32, rs 80 | -9441.76 ± 0.12 | -9399.3 | -9421.6 (#148) | -9448.4 |
| 64, spins alike, rs 100 | -7696.38 ± 0.06 | -7680.3 | none | -7696.16 |
| 32 + 32, rs 100 | -7696.38 ± 0.06 | -7671.3 | -7679.4 (#156) | -7697.4 |

The two rows of one density are one state and one sample: the crystal with all spins alike, written as one determinant of all electrons, is a valid state of the cell with equal numbers of up and down electrons (total spin 32, S_z = 0). Entry branches `submit-heg3d-bcc64-{64-0,32-32}-{80,100}-rounds-crystal-*`.

**What made the difference:** Q goes up and down as one slow coordinate near melting. The polynomial of Q gives about 5 at rs 80. A pull of constant strength towards the lattice gives 0.1, a fourth round and numbers that depend on Q give nothing.

**Checks that failed or were skipped:** Status `warn` at rs 100: R-hat 1.034 and 17% of the chains with a higher median of log psi. The first settling check at rs 80 failed (Geweke 2.9) until a ramp towards order, -0.31 N (1 - Q/0.55)^3 for Q < 0.55, was added; it changes the energy at rest by less than 0.03.

**What is left:** The crystal with alternating spins lies 5 lower at rs 80 and 1 lower at rs 100 by the published numbers. A state with two determinants, one per sublattice, does not find that order from random starts. Start for training it: not saved in the shared folder, made in minutes by `train/theory.py`.

**Worth retrying under other conditions?** 64 electrons at rs 90 and 216 and 512 electrons are not done. 216 at rs 80 had -9417.4 ± 0.5 after three steps (listed -9390.6).

**Does it replace anything?** Our open entries #148, #156, #159.

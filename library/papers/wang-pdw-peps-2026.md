---
title: Particle-hole asymmetry and a fluctuating pair-density-wave state in a lightly doped Mott insulator on the square lattice
authors: Hao-Xin Wang, Zheng-Yuan Yue, Wen-Yuan Liu, Zheng-Cheng Gu
year: 2026
link: https://arxiv.org/abs/2611.14101
code: none given
code_licence:
models: tJ
systems: open 6x6, 8x8, 12x12 and 16x16 squares and 6x16, 6x32, 8x16 open strips; J=0.4 (6x6 at J=0.3); t' from -0.5 to 0.2; 1/32 to 1/8 holes
energy_kind: variational, extrapolated
comparable: yes for tJ/square_64_O_h8_J0.4 (open 8x8, 8 holes, J=0.4, t'=0, with the -n n/4 term; the paper gives totals in units of t)
read: part
experiments: Q-19
entries:
added: 2026-12-24, Claude
---

**Main result:** On the open 8x8 lattice with 8 holes a projected entangled pair state (PEPS) with bond dimension 24 reaches a total energy of -39.512(1), which is -0.61738(2) per site. The authors point out themselves that this is 0.0053 per site below Dong et al. 2020, the source of the listed value. The holes form one stripe along a lattice axis, not a diagonal one. The stripe is an antiphase wall of the antiferromagnet, with two hole-rich islands left and right of the center and few holes at the parallel edges.

**Energies against the listed ones:**

| cell | theirs | listed | difference |
|---|---:|---:|---:|
| tJ/square_64_O_h8_J0.4, PEPS with bond dimension 24 | -0.61738(2) | -0.61212(2) | -0.0053 |
| same cell, DMRG with 40,000 states | about -0.6172 | -0.61212(2) | -0.0051 |

The DMRG value is read from their Fig. 26, so it is good to about 0.00003 per site. No other listed cell matches.

**What we use it for:**

- A convergence curve for our DMRG on this cell. We read these totals from Fig. 26: about -39.420 at 15,000 states, -39.449 at 20,000, -39.468 at 25,000, -39.482 at 30,000, -39.492 at 35,000 and -39.501 at 40,000. Per site that runs from -0.6159 to -0.6172. The states are counted with particle number and Sz only. One spin multiplet of ours is worth about 3.3 of them.
- The right starting state: a horizontal hole stripe through the two middle rows, with the antiferromagnet flipped across it. They found it with a temporary pinning field during a cheap first optimisation.
- PEPS with bond dimension 12 already gives about -39.365 (Fig. 26), or -0.6151 per site. Dong et al. used the same bond dimension and got -0.61212 with a diagonal stripe. So most of the early gain comes from the stripe direction or the optimiser, not from a larger network (our inference). The listed 8x10, 8x12 and 12x12 values come from the same diagonal-stripe calculations and may be equally soft.
- Test values on the open 8x8 lattice at J=0.4: -30.327531 for 2 holes (38,000 states) and -33.534191 for 4 holes (40,000 states). On open 6x6 with 2 holes at J=0.3: -14.820062 (20,000 states).

**On our CPUs:** Not as a whole. Each stochastic reconfiguration step uses 12,800 to 51,200 samples, a run on 12x12 takes 200 to 500 steps, and the main cost grows as the sixth power of the bond dimension. Their DMRG runs on GPUs. The stripe start, and a check that our DMRG state really has this stripe, cost almost nothing.

**Watch out for:**

- The extrapolated DMRG energy, -39.5042, lies above the PEPS energy, so it is wrong. A straight-line extrapolation in truncation weight is not safe on this cell even at 40,000 states.
- The PEPS run started from a stripe-pinned state. It shows that the stripe is good, not that the optimiser finds it alone.
- The 12x12 results are at 1/12 to 1/16 holes, partly without fixed particle number. They don't match our 12x12 cell with 18 holes.
- We read the methods, the energy tables and appendices C and D. We skimmed the pairing and momentum sections.

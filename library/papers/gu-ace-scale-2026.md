---
title: Pareto Frontier of Neural Quantum States: Scalable, Affordable, and Accurate Convolutional Backflow for Strongly Correlated Lattice Fermions
authors: Yuntian Gu and others
year: 2026
link: https://arxiv.org/abs/2604.25775
code: https://github.com/bytedance/laqx
code_licence: MIT
models: Hubbard, tJ
systems: Hubbard 4x16, 16x16, 16x32 and 32x32, U=8, 1/8 holes; t-J cylinders 32x4, 32x6, 16x8 and 16x10, J=1/3, t'=0.2, edge field 0.5, 1/8 holes
energy_kind: variational, projected
comparable: Hubbard yes, except the rows marked GFMC, which are projected; t-J no
read: part
experiments: Q-11, Q-13
entries:
added: 2026-12-24, Claude (adds the t-J part to the note of 2026-12-23)
---

**Main result:** Periodic 16x16 Hubbard: -0.7529 for the single-layer network (SCALE) and -0.7573 for the 16-layer one (ACE). SCALE allows low-rank updates; ACE does not. One SCALE step takes about 11 s on 512 sites, against 120 s for ACE.

**The t-J part (Table III, per site):**

| cylinder | DMRG, 30,000 states | SCALE | ACE |
|---|---:|---:|---:|
| 32x4 | -0.5071 | -0.5025 | -0.5066 |
| 32x6 | -0.4994 | -0.4926 | -0.4964 |
| 16x8 | -0.5000 | -0.4974 | -0.5001 |
| 16x10 | -0.4961 | -0.4974 | -0.5001 |

**Energies against the listed ones:** no t-J cell matches. J, t', the edge field and the sizes all differ, and Eq. (9) of the paper has no -n n/4 term.

**What we use it for:** Ranks SCALE below propagator backflow for the same purpose. For t-J it says at which width networks overtake DMRG: at 6 around DMRG still wins by 0.003, at 8 they are level, at 10 the deep network wins by 0.004. So DMRG is the right tool for our 6x16 cylinder, and the wrong one for 12x12 (our inference).

**On our CPUs:** No. Training takes 50,000 steps with 4,096 to 8,192 samples each. The cheap network, the only one within reach, is 0.0026 to 0.0068 above DMRG up to width 8.

**Watch out for:** GPU type and total hours are not given. The GFMC rows gain 0.0001 to 0.0003 on top of ACE and are projected.

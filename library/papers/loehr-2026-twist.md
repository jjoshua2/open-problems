---
title: Toward the thermodynamic limit with twist-conditioned neural network backflow
authors: Kieran Loehr, Bryan K. Clark
year: 2026
link: https://arxiv.org/abs/2612.27931
code: none found in the text
code_licence: 
models: Hubbard
systems: square lattice, U = 8, t' = -0.2, 1/8 holes; trained on 8x8 at any twist; evaluated at 16x16, 24x24, 32x32, 8x16, 8x24, 8x32, 16x32, periodic and twisted
energy_kind: variational
comparable: yes, the periodic cells and couplings match listed rows
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** One neural backflow determinant is trained on the 8x8 cell while the boundary twist is drawn at random, and the twist is an input of the network. The orbitals of an m times longer cell are then assembled from the 8x8 orbitals at the m twists that together make up that cell's boundary condition. Nothing is optimised on the large cell. For electrons without interaction the construction is exact. The energies per site at periodic boundaries stay between -0.7446 and -0.7455 without symmetry projection on every larger square and rectangular cell with the stripes along the good side. These states are stripes 4 sites apart (half filled) with a spin period of 8 and **no pairing**. The authors report that they are below every other unprojected backflow state in their table. One Lanczos step on 16x16 gives a further 0.0016.

**What we use it for:** Four things.
1. *Assembling long cells.* To double a side at periodic boundaries the needed twists are only 0 and pi, that is, periodic and antiperiodic small cells. My inference: real arithmetic is enough for this case, and our kernel tables already run on antiperiodic edges. We carry tables between sizes, but we refit the stripe orbitals on each cell; here the orbitals are carried too.
2. *Training over twists.* Periodic 8x8 is their hardest twist, because the free-electron shell is open there. Training over twists prevents learning that one shell. The authors also found that a network trained on random twists from scratch was worse at the periodic point (by 0.0037) than one started from a periodic state.
3. *Projection after tiling is cheap.* The assembled state already repeats under shifts by 8, so only the shifts within one 8x8 cell are needed, whatever the length.
4. *Training through the projection.* Appendix G, 8x8 periodic: plain -0.74493(9); the finished state projected onto shifts -0.74679(8); trained with the projection inside, -0.74933(4). Projecting afterwards therefore gave less than half of the total gain.

They sample a mixture of the plain density and its symmetry images, which keeps every weight between -1 and 1, and read all symmetry sectors from the same samples. Our `proj.py` already uses a bounded mixture weight.

**Watch out for:** On 16x32 the energy depends on the direction of the stripes; the table has a long-side and a short-side stripe value, and the short side is worse (-0.74475(4)). Training used a network with 6,950,528 parameters. That our small tables tile as well is not shown by anybody. The best momentum sector is not always zero: on 16x16 it is (0, pi). In the one case the authors tried, tiling separately trained fixed-twist states was worse than tiling the twist-conditioned one, even after aligning the stripes by hand.

**Energies against the listed ones:** energies per site, periodic, U = 8, t' = -0.2, 1/8 holes. A minus sign means that the paper is lower.

| cell | theirs, plain | theirs, projected | listed | projected minus listed |
|---|---|---|---|---|
| 8x8 | -0.74514(3) | -0.74714(3) | -0.75058(1) | +0.0034 |
| 8x16 | -0.74500(3) | -0.74606(5) | -0.7419 | -0.0042 |
| 8x24 | -0.74533(3) | -0.74607(5) | -0.7423 | -0.0038 |
| 8x32 | -0.74536(3) | -0.74585(5) | -0.7420 | -0.0039 |
| 16x32, long side | -0.74534(4) | -0.74576(5) | -0.7371 | -0.0087 |
| 16x16 | -0.74455(4) | -0.74508(5); -0.74619(14) with one Lanczos step | -0.7466(38) | +0.0015 (+0.0004 with the step) |
| 24x24 | -0.74544(4) | -0.74581(4) | -0.74585(1) | level |
| 32x32 | -0.74543(4) | -0.74582(5) | -0.7476(37) | +0.0018, inside the listed error |

They are also below our own officially measured states: 8x16 (-0.743581(87)) by 0.0025, 8x24 (-0.743220(60)) by 0.0029 and 16x32 (-0.739288(75)) by 0.0065. On 8x16 and 16x32 even the plain state is lower than ours.

**On our CPUs:** Training took 100,000 steps at 4.5 seconds on one GH200 GPU, and about 300 GPU-hours for everything. The network is out of reach for us, but the assembly rule, the twist-averaged training and the projection within one cell are usable with our 1,800-parameter tables.

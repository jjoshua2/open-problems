---
title: Closely competing valence bond crystal orders in the ground state of the spin-1/2 antiferromagnetic Heisenberg model on the pyrochlore lattice: a large scale unrestricted variational study
authors: R. Cheng, T. Li
year: 2025
link: https://arxiv.org/abs/2509.13746
code: none given
code_licence: unknown
models: Heisenberg
systems: pyrochlore, periodic, L x L x L primitive cells of 4 sites, L = 2, 4, 6, 8 (32, 256, 864, 2048 sites)
energy_kind: variational, extrapolated
comparable: yes at 256 sites (4x4x4 primitive cells); the other sizes are not listed
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** letting every orbital of a projected determinant vary, without imposing any symmetry, ends in a bond crystal with a 32-site cell. A nearest-neighbour mean field with only 224 numbers (96 hoppings, 96 pairings, 32 potentials) already holds that pattern and gives -0.4825 per site at 256 and 864 sites. The full version gives about -0.4855 at 256, -0.4848 at 864 and -0.4847 at 2048. A crystal of separate hexagons ends within 0.0001 of the same energy at 864 sites.

**What we use it for:** (1) the 224-number start costs almost nothing in size: fit it at 256 sites and reuse it unchanged at 1024. It should beat copying long-range pair amplitudes, which gave us -0.4815 to -0.4819 unfitted. (2) Their optimiser: a short-memory BFGS, restarted every K steps, which stores only 2K vectors and needs no matrix solve. That suits our fits with thousands of numbers.

**Watch out for:** the 32-site pattern needs an even number of primitive cells in each direction. The 1024-site cubic cell and the 128-site one allow it, the 108-site cell doesn't, and the 432-site cubic cell doesn't either (our geometry argument, not theirs). Later logs of ours call the 16-site cubic pattern of arXiv 2311.11561 the right one at 128 sites, so test both. The hexagon start fits none of the listed cells: see schafer-2023-hexagon.

**Energies against the listed ones:** 

| Cell | Theirs | Listed | Ours, own or verifier runs |
|---|---:|---:|---:|
| pyrochlore 4x4x4, 256 | about -0.4855 | -0.485584 | -0.490393(21) |

The paper gives four decimals without an error bar. The listed value agrees with it to that precision.

**On our CPUs:** the 224-number fit is within reach at 256 sites. The full fit has 262,144 numbers at 256 sites and nearly 3 million at 864; they needed thousands of steps. The computer time isn't stated.

**Read:** method, results on energies, hexagon comparison; the discussion of correlations skimmed.

**Our work on it:** claims [X-spin-phase-map](../../claims/X-spin-phase-map.md), [X-pyrochlore-128-sum](../../claims/X-pyrochlore-128-sum.md).

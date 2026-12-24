---
title: Abundance of Hard-Hexagon Crystals in the Quantum Pyrochlore Antiferromagnet
authors: R. Schäfer, B. Placke, O. Benton, R. Moessner
year: 2023
link: https://arxiv.org/abs/2210.07235
code: none given
code_licence: unknown
models: Heisenberg
systems: pyrochlore, ruby and checkerboard lattices, infinite (series in the dressing parameter)
energy_kind: variational
comparable: no: infinite lattice
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** cover the lattice with hexagons that share no site, put each in its six-spin ground state, and act with exp(-alpha V), where V holds only the bonds between hexagons. This one-number state has -0.489472(8) per site on the infinite pyrochlore lattice, lower than plain projected pair states.

**What we use it for:** the idea of the dressing, not the crystal. Damping only the weak bonds V leaves the strong units alone, whereas our factor uses the whole local energy. A two-number version, one for strong bonds and one for weak bonds, is a small change to our factor for pyrochlore and for the pinwheel shuriken state. This is our suggestion; the index shows no trial of it.

**Watch out for:** **the crystal fits none of the listed pyrochlore cells.** I checked by exact cover: 48, 96, 108, 192 and 432 sites have no covering, and 64, 128, 256 and 1024 aren't divisible by 6. The same program finds coverings at 144 (2x3x6) and 864 (6x6x6) sites, as the papers say. It only allows hexagons of the infinite lattice, not loops around the cell. So hexagon starts are not worth a run on our cells. The published gain also comes from an operator that we can't evaluate exactly as an amplitude at these sizes.

**Energies against the listed ones:** no cell matches. For scale, the energy is an upper bound for the infinite lattice only, so the listed 432- and 1024-site values, -0.48851 and -0.48800, lie above what one number achieves there.

**On our CPUs:** the covering check takes under a second per cell (`tools/hexcover.py` in this folder). The split factor needs the same ratios as our present one, with the local energy summed in two parts.

**Read:** main text on the state, method and result sections of the supplement.

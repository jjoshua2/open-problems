---
title: Neural Wave Functions for High-Pressure Atomic Hydrogen
authors: D. Linteau, S. Moroni, G. Carleo, M. Holzmann
year: 2025
link: https://arxiv.org/abs/2504.07062
code: https://github.com/cqsl/metallic-hydrogen
code_licence:
models: hydrogen in three dimensions
systems: body-centred cubic hydrogen, density parameter 1.31, periodic, 16, 54 and 128 atoms; liquid and molecular phases
energy_kind: variational
comparable: no: three-dimensional periodic hydrogen is not a listed cell
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** a state with only 2,889 parameters, the same for every size, matches or beats projector Monte Carlo with backflow nodes in metallic hydrogen. It is a Slater determinant of simple Gaussian-sum orbitals evaluated at shifted electron positions, times a pair Jastrow; a small message-passing network supplies the shifts. For 128 atoms it gives -0.49962(2) hartree per atom against -0.49922(2).

**What we use it for:** the best template we found for the metallic 1.0 bohr chain: a filled band times a compact coordinate backflow in place of a pairing form.

**Watch out for:** it is 2 to 5 mHa per atom above diffusion Monte Carlo in molecular phases, so we expect it to suit short spacings and not long ones. A chain is one-dimensional, and its orbitals must include wide outer ones, which this paper did not need.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** 72 hours on one H100 for the shared training over many geometries. With a few thousand parameters a single chain should be within reach of 4 cores; that is our estimate, not theirs.

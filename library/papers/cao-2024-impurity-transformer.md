---
title: Vision Transformer Neural Quantum States for Impurity Models
authors: Xiaodong Cao, Zhicheng Zhong, Yi Lu
year: 2024
link: https://arxiv.org/abs/2408.13050
code: none noted
code_licence: 
models: Impurity
systems: one- and three-orbital Anderson models, 40 bath sites per spin-orbital, semi-elliptic bath
energy_kind: variational
comparable: no, a different bath and geometry from the listed impurity cells
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** In a basis of natural orbitals only a few electron configurations carry most of the weight. The authors keep the most probable configurations, add everything the Hamiltonian connects to them, and keep the best again, instead of sampling. For the same number of states the error is at least ten times smaller than with Monte Carlo. For three orbitals a network of a few thousand parameters matches a matrix product state of bond dimension 4,000; the matrix product state agrees on the spin fluctuations only at 5,000.

**What we use it for:** The natural-orbital basis, as a way to lower the bond dimension of our own matrix product runs on the open cells with 119 and 309 bath sites. It is related to the orbital-ordering tests F-135 and O-42.

**Watch out for:** The energy over a chosen set of configurations is not the energy the verifier computes. Rotating the bath fills in many hopping terms, which makes the Hamiltonian harder for DMRG. A state in rotated orbitals can only be entered if the verifier accepts that basis, which we did not check. The one-orbital case is already easy for DMRG.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** 1,000 steps on one V100 GPU, with a few thousand to about 20,000 parameters. Small enough for us, but the listed cells are already converged to parts per billion, so there is no room for a network state.

**Read:** main text in full, supplement not read.

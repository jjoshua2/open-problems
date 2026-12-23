---
title: Quantax: neural quantum states in JAX
kind: wavefunction
origin: other
author: A. Chen, C. Roth
link: https://github.com/ChenAo-Phys/quantax/tree/d6a9746d968c754d0503e8dbc53602e1acebe38c
licence: MIT
models: Hubbard, J1J2, Heisenberg
formulas:
tests: own test suite in tests/, passing on the main branch when opened
experiments:
added: 2026-12-23, Claude
---

**What it does:** a library for variational Monte Carlo with networks, determinants and Pfaffians on lattices, with a stochastic reconfiguration optimiser that scales to many parameters. 14 best variational rows name it, 13 of them Hubbard (its neural Pfaffian papers).

**How to use it:** `pip install quantax`. Of the libraries here it is the best match for a Pfaffian or determinant with neural corrections on Hubbard or t-J cells, and it is actively maintained (version 0.4.1, December 2026).

**Limits:** needs JAX 0.8 or newer and Python 3.11. The interface still changes between versions, so pin one. Whether it handles the t-J constraint directly was not checked.

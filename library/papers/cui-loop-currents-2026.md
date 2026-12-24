---
title: Minimal loop currents in doped Mott insulators
authors: Can Cui, Jing-Yu Zhao, Zheng-Yu Weng
year: 2026
link: https://arxiv.org/abs/2602.21206
code: none given (DMRG uses the ITensor library)
code_licence:
models: tJ
systems: open 8x8 with 1 and 2 holes at t/J=3; smaller and larger squares for other quantities
energy_kind: variational
comparable: yes for tJ/square_64_O_h1_J0.333333, after dividing by 3 (the paper sets J=1 and t=3)
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** One hole on the open 8x8 lattice has a doubly degenerate ground state that carries circulating spin and charge currents. DMRG gives a total energy of -72.979 in units of J. A trial state with a phase that winds around the hole and an opposite winding around a nearby plaquette gives -71.467.

**Energies against the listed ones:**

| cell | theirs | listed | difference |
|---|---:|---:|---:|
| tJ/square_64_O_h1_J0.333333, DMRG | -0.38009896 | -0.3800989583 | 0 |
| same cell, their trial state | -0.37222 | -0.3800989583 | +0.0079 |

-72.979 / 3 / 64 reproduces the listed number to every printed digit, so **this paper is very probably the source of the listed value** (our inference).

**What we use it for:**

- The listed value is soft. It is one DMRG run with at most 5,000 states, a largest truncation error of about 5.5e-6, and only Sz conserved as spin symmetry. Spin-symmetric DMRG with 1,500 to 2,000 multiplets covers as many states or more (our estimate, using our factor of 3.3), and it can be tightened from there.
- The sector: total spin 1/2, one hole. The two lowest states are degenerate, with angular momentum +1 and -1. A real state that breaks the four-fold rotation is therefore a valid ground state, and is the one DMRG should find.
- Their own comparison of trial states, in units of J: -67.98 for a plain hole wave, -71.42 after one Lanczos-like step, -72.98 for DMRG. For one hole, no simple trial state is competitive.
- The two-hole DMRG total is -76.08 in units of J, a second test value for our code.

**On our CPUs:** Yes, for the DMRG. Our multiplet code already runs this lattice. The trial state itself stays 2.1% above and is no use for a record.

**Watch out for:**

- Energies are in units of J with t=3, not in units of t.
- The energy has only five digits. A win by less than about 0.000003 per site could be rounding.
- We read the energy sections, tables III and IV and the DMRG appendix, not the spectral part.

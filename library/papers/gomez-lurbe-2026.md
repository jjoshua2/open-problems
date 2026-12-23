---
title: Sparse-QITE: discovering compact generators for quantum imaginary-time evolution via regularization methods
authors: Gomez-Lurbe, Ion, Acevedo, Angles-Castillo
year: 2026
link: https://arxiv.org/abs/2610.20791
code: none given
code_licence:
models: TFIsing, Heisenberg
systems: periodic 8-site chains; Ising at J=1, h=0.5 and at J=0.5, h=1
energy_kind: variational, exact
comparable: yes after a factor 2 for the h=2 instance, see below
read: part
experiments: E-138
entries: 67, 68
added: 2026-12-23, Claude
---

**Main result:** a sparse version of a quantum-circuit algorithm needs far fewer operators for nearly the same energy. It is a method test on 8 sites, where exact diagonalisation is trivial.

**What we use it for:** its two energies are the variational values that our 8-site lookup-table entries beat: -1.063632625 at field 0.5 and -2.12661225 at field 2, per site.

**Watch out for:**
- The disordered case is run at $J=0.5$, $h=1$. The leaderboard instance is $J=1$, $h=2$, so every energy from the paper is multiplied by 2. Our entry uses the instance's units.
- Dense diagonalisation of the 256-dimensional problem, repeated here on 2026-12-23, gives -2.1272705588 and -1.0636352794. Our entries are right to the last printed digit.
- Both instances now have an exact row on the leaderboard, from this account. They are solved, and nothing further can be gained.

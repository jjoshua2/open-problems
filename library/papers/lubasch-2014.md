---
title: Algorithms for finite projected entangled pair states
authors: M. Lubasch, J. I. Cirac, M.-C. Banuls
year: 2014
link: https://doi.org/10.1103/PhysRevB.90.064425 (read as https://arxiv.org/abs/1405.3259)
code: none given
code_licence:
models: TFIsing, Heisenberg
systems: open square Ising lattices 11x11 (fields 2.0 to 4.0) and 21x21; open Heisenberg squares
energy_kind: variational
comparable: yes: Pauli matrices, J=1, open boundaries, energy per site
read: part
experiments: E-137
entries: 162, 163, 164
added: 2026-12-23, Claude
---

**Main result:** a careful study of how to contract and update finite tensor networks in two dimensions. Table VI gives Ising energies on the open 11x11 lattice for bond dimension 2, 3 and 4.

**What we use it for:** the bar for our three 11x11 entries.

| Field | Table VI, bond dimension 4 | Ours | Lower by |
|---:|---:|---:|---:|
| 2.8 | -2.99099(1) | -2.9910640 | 7.4e-5 |
| 2.9 | -3.08073(1) | -3.0807525 | 2.2e-5 |
| 3.0 | -3.17210(1) | -3.1721107 | 1.1e-5 |

**Watch out for:**
- The number in brackets is not a statistical error. It is the change from the previous imaginary-time step. At field 3.0 our gain equals that uncertainty, so the 3.0 entry is a tie in physics and a win on paper.
- The printed five decimals round at 5e-6. Quote our margin with that in mind.
- For field 3.0 there is one lower published number, -3.17212(4) from auxiliary-field Monte Carlo (arXiv 2411.07194). It is projected, and our value lies inside its error bar. That paper says its reference -3.17210 came from DMRG, but the number is this paper's tensor network result.
- [lami-2022](lami-2022.md) has -3.17208(1), above both.

---
title: Superconductivity in the two-dimensional t-J model
authors: S. Sorella, G. B. Martins, F. Becca, C. Gazza, L. Capriotti, A. Parola, E. Dagotto
year: 2002
link: https://doi.org/10.1103/PhysRevLett.88.117002 (read as https://arxiv.org/abs/cond-mat/0110460)
code: none given
code_licence:
models: tJ
systems: 8x8 periodic with 8 holes at J=0.4; also chains, two-leg ladders and 6x6 with 6 holes
energy_kind: variational, projected, extrapolated
comparable: yes, same Hamiltonian, cluster and units (per site, t=1)
read: part
experiments: E-134, V-103, F-134
entries: 64, 109
added: 2026-12-23, Claude
---

**Main result:** three energies per site for 8 holes on the periodic 8x8 lattice at $J/t=0.4$ (text of page 3):

| Kind | Energy per site | On the leaderboard as |
|---|---:|---|
| Projected BCS state with Jastrow factor, plain VMC | -0.64266(8) | variational, the official value to beat |
| Fixed node on top of two Lanczos steps | -0.66672(6) | projected |
| Zero-variance extrapolation | -0.671(1) | extrapolated |

**What we use it for:** -0.64266 is the bar in our two t-J entries. The real target is lower. A competing open entry (scidis, pull request 61) claims -0.663367(56), and ours in pull request 109 claims -0.665542(125).

**Watch out for:**
- The Hamiltonian in Eq. (1) contains $-\tfrac14 n_i n_j$ in the exchange term. This matches the instance (`nn_term: true`) and our code, so no shift is needed. A paper without that term differs by $+\tfrac{J}{4}\langle n_i n_j\rangle$ per bond.
- The paper itself calls -0.66672 its best *variational* energy, because the lattice fixed-node energy bounds the exact energy from above. The leaderboard files it as projected. Our -0.665542 is still 0.0012 above it, so don't describe our state as better than this paper's best.
- The variance extrapolation leaves about 0.005 per site below our entry.
- A later paper of the same group (arXiv 1111.5158) treats $J/t=0.4$ on 98, 162 and 338 sites, but gives its energies only in plots and not for this cell.
- Two web searches and the leaderboard's sources on 2026-12-23 found no newer variational value for this cell. The recent neural-network paper that has t-J energies (arXiv 2604.25775) uses $J=1/3$ with next-nearest hopping on cylinders.

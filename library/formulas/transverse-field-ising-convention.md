---
title: Transverse-field Ising convention, and the exact energy of the periodic chain
origin: standard
source: dao-2026, lubasch-2014, lami-2022
models: TFIsing
status: checked
checked_how: Claude 2026-12-23: the closed form gives our two chain entries to 16 digits, own 3x3 and 4x4 diagonalisation matches the verifier MPO, Hamiltonians read in arXiv 1405.3259 and 2201.00810 and, for arXiv 2606.25600, in QMBL's reading note
code: verifier-lattice-scorer, dmrg-ising-parity-basis, ed-spin-lanczos
experiments: E-137, E-138, E-139
added: 2026-12-23, Claude
---

$$
H=-\sum_{\langle ij\rangle}\sigma^z_i\sigma^z_j-h\sum_i\sigma^x_i
$$

$$
\frac{E_0}{N}=-\frac1N\sum_{k}\sqrt{1+h^2+2h\cos k},\qquad k=\frac{(2m+1)\pi}{N},\  m=0,\dots,N-1\quad(\text{periodic chain, } N\text{ even})
$$

**Symbols:** Pauli matrices, coupling 1, energy per site $E/N$. A 2D lattice with open edges has $2L(L-1)$ bonds.

**Values:** 8-site chain: $h=0.5$ gives $-1.0636352793925345$, $h=2$ gives $-2.127270558785069$. So a lookup table or a run is not needed for a periodic chain of any length.

**Baselines our 2D entries are compared with** (all the same Hamiltonian, open edges):

| cells | baseline | note |
|---|---|---|
| 8x8, 10x10 at h 3 | [Dao, arXiv:2606.25600](https://arxiv.org/abs/2606.25600), Tables 2 and 3 | the paper's own DMRG, labelled "not exact". No bond dimension is given, so it is a soft target |
| 11x11 at h 2.8, 2.9, 3 | [Lubasch et al., arXiv:1405.3259](https://arxiv.org/abs/1405.3259), Table VI | finite PEPS, printed per site to 5 decimals: 1e-5 per site is 0.0012 in the total |

At 11x11, h 3, our margin (0.00129 in the total) is about the error the paper itself prints, 1 in the last digit. Treat it as thin. The other four margins are at least twice their digit.

**Signs:** on these bipartite lattices the spectrum does not depend on the signs of the coupling and of $h$ ([Lami et al., arXiv:2201.00810](https://arxiv.org/abs/2201.00810) use $+h$).

**In the code:** [operator](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py#L422-L446).

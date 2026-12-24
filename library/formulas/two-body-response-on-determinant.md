---
title: Two-body response inside a determinant, with smoothed operators
origin: ours
source:
models: Hubbard
status: checked
checked_how: contractions against exact insertion of the operators and an independent dense matrix; amplitudes and local energies two ways (1e-12); all parameter derivatives by finite differences; local energies against the official verifier's Hamiltonian (1e-12). Claude, 2026-12-23
code: hubbard-response-engine
experiments: N-04
carries_to: tJ
carry_tried: no
added: 2026-12-23, Claude
---

$$
\Psi(x)=\Psi_0(x)\Big[c_0+\sum_k c_k f_k(x)\Big],\qquad
f_k(x)=\sum_{i,\;j\in\{i,\,\mathrm{nn}(i)\}}T_k(x_i,x_j,\ell_i)\,\frac{\langle x|R(x)\,\hat O_k^{ij}\,|\Phi\rangle}{\langle x|R(x)|\Phi\rangle}
$$

$$
\tilde c^\dagger=c^\dagger e^{-\tau\max(0,\varepsilon-\mu)},\quad \tilde c=e^{-\tau\max(0,\mu-\varepsilon)}c,\qquad
\langle\tilde c^\dagger_a\tilde c_b\rangle=G_{ba},\quad G=(b\Phi)\,W^{-1}(R\,g),\quad W=R\Phi
$$

**Symbols:** $\Psi_0=J\det(R(x)\Phi)$ is any determinant whose rows $R(x)$ depend on the configuration, here the [propagator state](propagator-backflow-in-plane-stripe.md). $\hat O_k$ is a two-electron operator on a site or a bond, made of $\tilde c^\dagger,\tilde c$: density-density, spin-spin along and across the order, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. $T_k$ picks the states of the two sites in x and the place $\ell_i$ in the stripe. $\varepsilon$ is the free band, $\tau=0.4/t$, g and b are the two smoothing matrices. Every value is a Wick product of entries of G.

**Why it helps:** it is first-order perturbation theory written into the amplitude. The bracket can vanish where $\Psi_0$ doesn't and stays finite where $\Psi_0$ vanishes, so it moves the zeros, which no Jastrow factor can.

**Where it comes from:** upstream PR #118 (scidis, MIT) used a linear response of this kind on a paired stripe with long-range tables. Taking that state apart (N-04) showed that this part gives all of its gain, and the sum over two spin orders none.

**What each piece is worth** on 6x16, 42+42, U = 8, energy per site, held-out samples of a state at -0.7551: smoothed density, spin and one-electron operators up to neighbours -0.0028; plus hops with a spectator and pair hops -0.0033; plus dependence on the place in the stripe -0.0035; partners up to distance two -0.0001 more. Without smoothing the gain is mostly gone on #118's state. Training $\Psi_0$ and c together after the fit gave about -0.0005 more.

**Limits:** the bracket is a sum, not a product, so the gain per site shrinks on longer cells. It can't be exponentiated: the terms diverge at the zeros of $\Psi_0$.

**Cost:** a hop changes R by a matrix of rank r of about 19, and $G'=G+(b\Phi W^{-1}U)S^{-1}P(g-\Phi W^{-1}Rg)$ with $S=1+P\Phi W^{-1}U$, where R changes by $UP$. About 0.1 ms per local-energy term on one CPU thread for 6x16.

**Other problems** (our inference, not tested): t-J, and any determinant or pairing state on a lattice. In continuous space the same idea is a linear response in pair operators.

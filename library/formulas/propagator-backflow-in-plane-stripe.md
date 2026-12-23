---
title: Propagator backflow with the stripe order in the spin plane and a reacting transverse field
origin: ours
source: liu-zhang-propagator-backflow-2026
models: Hubbard
status: checked
checked_how: amplitudes, local energies, sampling and all parameter derivatives against an independent determinant and NetKet's Hamiltonian on every 4x4 configuration with 2+2 electrons (Claude, 2026-12-23)
code: hubbard-propagator-engine
experiments: Q-10, Q-11
carries_to: tJ
carry_tried: no
added: 2026-12-23, Claude
---

$$
\Psi(x)=J(x)\,\det W(x),\qquad
W_{(k\sigma),m}=\sum_a B_\sigma[r_k,a;\,c(r_k),x_a]\,D_\sigma[a]\,(x)\left(\Phi_{a\sigma,m}+X_\sigma[a]\,(x)\,\Phi_{a\bar\sigma,m}\right)
$$

$$
\log D_\sigma[a]=h^0_\sigma[a;x_a]+\sum_{d}h_\sigma[a,d;x_a,x_{a+d}],\qquad
X_\sigma[a]=\eta_a\Big(e^0_\sigma[a;x_a]+\sum_d e_\sigma[a,d;x_a,x_{a+d}]\Big)
$$

**Symbols:** $x_a$ is the state of site a: empty, up, down or both. $r_k$ is the site of electron k with spin σ, and $c(r_k)$ is 1 when that site is doubly occupied. $B$ is a short hopping kernel (up to three steps) whose value depends on what sits at both ends. $D$ is the field an electron feels, one number per site and spin, from a table over the site and its four neighbours. $X$ mixes the two spins. $\Phi$ holds $N_\uparrow+N_\downarrow$ orbitals over both spins, and $\eta_a$ is the staggered sign of the stripe with a flip at every wall. J is a pair Jastrow for charge, spin and doubly-occupied-or-empty sites, times one- and two-site tables.

**Why in the plane:** with the staggered moment along x instead of z, the mean-field state mixes up and down. Projected on the fixed numbers of up and down electrons, it already contains spin exchange between neighbours. With the moment along z, no choice of local tables could supply that.

**Holds when:** any parameters give an upper bound. Tables are tied by the symmetry of the stripe (period along the long axis, translations across it, reflections, spin flip), which leaves about 1,000 to 1,400 numbers. They don't depend on the cell size, so they carry over.

**What each piece was worth** on 6x16 at 1/8 holes, U = 8, own sampling, energy per site: site field only -0.7506(2); field from neighbours, both-ends kernel and moment along z -0.7534(1); moment in the plane -0.7543(2); reacting transverse field -0.7553(2).

**What added nothing once those are in:** second-neighbour fields, a hopping that depends on both ends inside the determinant, stripe-dependent kernels and Jastrow factors. Neighbour counts as in [lattice-three-site-factors](lattice-three-site-factors.md) still carry about 1% of the local-energy variance.

**In the code:** `research/hubbard-backflow/pbf.cpp` on branch `claude-q10-hubbard-backflow-20261223`. One hop changes the field on about 8 sites, so a ratio is a determinant of size about 17 and doesn't grow with the lattice.

**Other problems** (our inference, not tested): t-J and other fillings directly. Triangular lattices would need a spiral instead of a collinear order in the plane.

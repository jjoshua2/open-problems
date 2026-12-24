---
title: Uniform exchange count and global spin recoloring for a localized singlet
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Codex Q-06, 2026-12-23, localized quadrature masses at four sizes and a 49152-draw BCC54 proposal check in release/data/checks.json
code: site-assignment-spin-sampler
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

$$
a_k=\int_0^1(-t)^k(1-t)^{m-k}dt
=\frac{(-1)^k}{(m+1)C_k},\qquad C_k=\binom{m}{k}.
$$

**Perfect localization**

For \(N=2m\) electrons on \(m\) sites of each sublattice \(A,B\), take one electron per site with unit orbital amplitude only at its own site. In a balanced coloring \(\sigma\), \(k\) is the number of down electrons on \(A\), equal to the number of up electrons on \(B\). In fixed site order the only surviving determinant term of the [singlet pencil](collinear-singlet-pencil.md) contributes one factor \(-t\) per up electron on \(B\) and \(1-t\) per down electron there. Integrating the dimensionless rotation variable \(t\) gives the amplitude \(a_k\) up to a common sign and scale. For each \(k\) there are \(C_k^2\) colorings, hence \(C_k^2|a_k|^2=1/(m+1)^2\). The normalized count distribution is uniform on \(0,\dots,m\).

**Finite width**

Split the coordinates \(X\) into two groups of size \(m\) independently of the measured spins. Draw \(k'\) uniformly and choose \(k'\) distinct points uniformly in each group. Label the selected points on \(A\) down and those on \(B\) up. Give the other points in each group the opposite label. On unordered same-spin coordinates, the probability of proposing a particular coloring \(\sigma'\) is \(q(\sigma'|X)=1/[(m+1)C_{k'}^2]\). With full amplitude \(\Psi\), the Metropolis acceptance is \(\min(1,e^\ell)\) where
$$
\ell=2\log\left|\frac{\Psi(X,\sigma')}{\Psi(X,\sigma)}\right|
       +2(\log C_{k'}-\log C_k).
$$
Thus a perfect partition in the ideal limit accepts every proposal. At finite overlap the histogram need not be flat.

For the triangular stripe use a one-to-one assignment of electrons \(i\) to sites \(j\) minimizing the sum of costs
$$
f_{ij}=(X_i-r_j)L^{-1},\qquad
c_{ij}=\|(f_{ij}-\mathrm{round}(f_{ij}))L\|^2.
$$
Here \(L\) has cell vectors as rows and \(X_i,r_j\) are electron and site row coordinates in units of \(r_s\) bohr. The costs are squared scaled lengths. Componentwise rounding of fractional displacements defines a proposal cost even for skew cells where it may miss the closest image. The split must survive spin relabeling. For degenerate assignments use a label-independent tie break.

**In the code**

See the [full redraw](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/run.py#L114-L133), [assignment](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/follow/assign.py#L19-L42) and [localized checks](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/check.py#L96-L126). The [saved maximum mass errors](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/data/checks.json) were below \(1.1\times10^{-13}\) at 54, 64, 108 and 128. The BCC54 proposal histogram gave \(\chi^2=31.54\) over 28 bins, with zero measured log proposal ratio error. This checks the proposal and ideal combinatorics. Equilibration at finite width needs independent evidence.

**Other problems**

Our inference for Hubbard is to try a direct partition of singly occupied sites on a bipartite lattice. Holes and double occupancies require a new conditional count and a reversible proposal for that occupancy pattern.

---
title: The electrons per momentum across the ladder label a stripe determinant, and training can't change them
origin: ours
source: liu-zhang-propagator-backflow-2026
models: Hubbard
status: checked
checked_how: Claude 2026-12-24: computed with stripes.py and symcheck.py on every trained U = 12 state; the counts before and after training are the same integers, and states with other counts converge to other energies
code: hubbard-propagator-engine
experiments:
carries_to: tJ, HEG2D
carry_tried: no
added: 2026-12-24, Claude
---

$$
n_k=\mathrm{tr}(P\,\Pi_k),\qquad \Pi_k=\frac1{L_x}\sum_{r=0}^{L_x-1}e^{-2\pi i k r/L_x}\,G^r,\qquad P=\Phi\Phi^\dagger,\qquad \sum_k n_k=N
$$

**Symbols:** $\Phi$ the orthonormal occupied orbitals of both spins together ($2L\times N$), $G$ the translation by one site across the ladder combined with a half turn of the in-plane moment, $L_x=6$ the number of sites across, $k=0,\dots,5$. Mirror symmetry gives $n_k=n_{6-k}$, so four numbers are enough: $n_0+2n_1+2n_2+n_3=N$.

**Holds when:** the stripe is uniform across the ladder and every trained table is shared by all sites. Then $P$ commutes with $G$ at every step, and each $n_k$ is a trace of a projector, so an integer. Smooth training can't change an integer. The local gates commute with $G$ too when the occupations are moved along, so they can't change it either.

**What it means in practice:** the right counts have to be in the starting orbitals. At U = 12 and 1/8 holes the best found are, per 16 rows, 16, 13, 13, 16 for t' < 0 and 14, 14, 14, 14 near t' = 0.1, and per 24 rows 19, 22, 22, 19 at t' = 0.25. A wrong count costs 0.01 to 0.04 per site at equal training. The counts should also close a shell: 39, 33, 33, 39 on 6x40 leaves an open one and stays near -0.617, where 40, 33, 32, 40 gives about -0.6287 at t' = -0.3 to -0.35.

**In the code:** `restripe.py` fills given counts, `stripes.py` compares them before training, `symcheck.py` prints them for a finished state. All in [research/hubbard-backflow](https://github.com/jjoshua2/open-problems/tree/ab136d1b19afb916ef324621e6d460e599ea0324/research/hubbard-backflow).

**Other problems** (our inference, not tested): the same count exists for any determinant that keeps a translation or a rotation, for example on t-J cylinders or for crystal states of the electron gas. Before long training, list the possible counts and screen them.

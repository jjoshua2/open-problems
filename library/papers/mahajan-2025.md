---
title: Structure and dynamics of electron-phonon coupled systems using neural quantum states
authors: A. Mahajan, P. J. Robinson, J. Lee, D. R. Reichman
year: 2025
link: https://doi.org/10.1103/p8qz-p45d (read as https://arxiv.org/abs/2405.08701)
code: none given; plot data in the arXiv source
code_licence:
models: Holstein
systems: 30-site periodic chain, one electron, phonon frequency 0.5, nine couplings; other electron-phonon models
energy_kind: variational
comparable: yes: same Hamiltonian without zero-point energy, total energies, t=1
read: part
experiments: E-140, O-41
entries:
added: 2026-12-23, Claude
---

**Main result:** a small neural network describes polarons well, with the error falling fast as hidden units are added. Fig. 2 plots errors relative to a DMRG reference on the 30-site chain.

**What we use it for:** these energies were the listed values on nine 30-site instances. Our exact-diagonalisation rows, now accepted on the leaderboard, are lower on all nine.

**Watch out for:**
- **The data file behind Fig. 2 has a DMRG reference column that is lower than our rows at two couplings: -4.852879 against our -4.852623 at $\lambda=2.31$, and -6.117448 against our -6.117065 at $\lambda=2.97$. It does not beat us.** An independent diagonalisation on 2026-12-23 (phonons within 2 sites of the electron, converged in phonon number) gives -4.852547 and -6.117049. Going from range 1 to 2 changes these by 3.9e-3 and 1.6e-3, and from 2 to 4 by only 8e-5 and 2e-5. So the converged energies are ours to about 1e-5, and the reference is 2.5e-4 and 3.8e-4 too low there.
- The same column is too *high* by up to 1.2e-3 at $\lambda=1.65$ and 2.64. It scatters by up to 1e-3 from $\lambda=1.65$ up, so the smallest errors in Fig. 2 at strong coupling are not meaningful.
- The coupling in the paper is $\lambda = g^2/(2\omega t)$. The instance names use $g$.

---
title: Quantum Monte Carlo study of the ground state of the two-dimensional Fermi fluid
authors: N. D. Drummond and R. J. Needs
year: 2009
link: https://doi.org/10.1103/PhysRevB.79.085414
code: none given
code_licence:
models: HEG2D
systems: unpolarized, square cell; N 58 at rs 5 without twist averaging (Table I); twist-averaged N 50 to 114 at rs 1 5 10 (Table II)
energy_kind: variational, projected, extrapolated
comparable: yes for Table I and the three-body value in the text: same cell, Gamma, same Ewald constant (we reproduce its Hartree-Fock energy to nine digits)
read: part
experiments:
entries: 135
added: 2026-12-23, Claude
---

**Main result:** For 58 unpolarized electrons at rs 5, no twist: variational energies per electron of -0.1482110(8) (Slater-Jastrow), -0.1493851(6) (with backflow) and **-0.1495111(5) hartree (backflow plus a three-electron Jastrow term, given in the text of Sec. II)**. Fixed-node diffusion with backflow nodes gives -0.149741(2). Read from arXiv 1002.2122.

**What we use it for:** The strongest published bar for `HEG2D/square_58_P_29_29_5`. It also shows what a well optimised classic state reaches: 99.3% of the correlation energy with backflow and about 99.5% with the three-electron term.

**Watch out for:**

- **These energies are lower than our entry, and the leaderboard does not list them.** PR 135 claims -149059.4 ± 41.3 µHa per electron against a listed bar of -148800 ± 50. The backflow value here is 326 µHa lower than our entry and the three-body value 452 lower. The official data (version of 2026-12-22) has no row from this paper. So PR 135 as first submitted beats the listed value but not the literature. A new state of ours reaches -149783.6 ± 3.2, below the three-body value and the fixed-node value (log of N-09, 2026-12-24).
- **Convention checked by us.** Hartree-Fock for 29+29 plane waves in the square Gamma cell with the Madelung constant is -0.1002220063, and the paper prints -0.100222006. So cell, twist, units (hartree) and constant all agree.
- Table II is twist averaged. Do not compare those numbers with Gamma entries.
- It covers 58 electrons at Gamma only at rs 5. At rs 1, 10 and 20 we found no better published variational value than [kwon-1993](kwon-1993.md), but the gap at rs 5 suggests the bars there are weak too.
- Not the same paper as [drummond-2009](drummond-2009.md), the phase diagram letter.

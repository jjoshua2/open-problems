---
title: Absence of static stripes in the two-dimensional t-J model by an accurate and systematic quantum Monte Carlo approach
authors: Wen-Jun Hu, Federico Becca, Sandro Sorella
year: 2012
link: https://doi.org/10.1103/PhysRevB.85.081110 (read as https://arxiv.org/abs/1111.5158)
code: none given
code_licence:
models: tJ
systems: periodic tilted lattices of 98, 162 and 338 sites, and 12x12, 16x16, 24x24; J=0.4
energy_kind: variational, projected, extrapolated
comparable: no: same Hamiltonian, but energies are only plotted and no listed cell is among them
read: part
experiments: E-134
entries:
added: 2026-12-24, Claude
---

**Main result:** On periodic lattices at 1/8 holes, a paired trial state with stripes put in by hand melts back to a uniform one when all parameters are optimised. The authors find no stripes even after two Lanczos steps and fixed-node projection.

**Energies against the listed ones:** no cell matches.

**What we use it for:** the size of each improvement on top of a projected pairing state, on lattices larger than ours:

- One Lanczos step lowers the fixed-node energy per hole by about 0.05, almost independent of hole density. The second gives about 0.02 more. At 1/8 holes that is 0.006 and 0.0025 per site (our conversion).
- A state with both pairing and antiferromagnetism is better below about 10% holes. Above that, plain pairing is as good and simpler. For our periodic cell with 12.5% holes, extra antiferromagnetic parameters should bring little.
- The magnetic order should lie in the plane, so that the Jastrow factor in Sz can act on it. The amplitude is then a Pfaffian instead of a determinant.

**On our CPUs:** Yes. Our entry for tJ/square_64_P_h8_J0.4 already uses this family with separate weights for hopping and exchange. The paper suggests that a third step is worth less than the second, so a better base state matters more than another step (our inference).

**Watch out for:**

- Fixed-node energies on a lattice are upper bounds, but the leaderboard files them as projected.
- A few Lanczos steps do less per site as the lattice grows. The authors say so. The gains above were seen at 162 sites.
- The conclusion "no stripes" is for periodic lattices. DMRG and PEPS with open edges find them.
- The accuracy tests are in a supplement we did not open. The text quotes relative errors of about 0.002 and 0.003 for the best projected energies at 2 and 4 holes on 26 sites.

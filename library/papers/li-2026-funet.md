---
title: "Scaling universal Fermi network toward ground states: a diffusion Monte Carlo assessment"
authors: Y.-S. Li, S. Poldmaa, T. Ong, A. Abouelkomsan, T.-R. Chang, H. Lin and L. Fu
year: 2026
link: https://arxiv.org/abs/2607.25872
code: none found
code_licence:
models: HEG2D, QDot2D
systems: polarized N 16, hexagonal cell, Gamma, rs 30 (Table III); four electrons in a quantum dot in a field
energy_kind: variational, projected
comparable: yes for HEG2D/triangular_16_P_16_0_30, whose listed value comes from this table
read: part
experiments:
entries:
added: 2026-12-24, Claude (corrected version of the note of 2026-12-23)
---

**Main result:** The state is a sum of four determinants of simple orbitals, each multiplied by its own complex symmetric network. The orbitals see only their own electron, so all correlation sits in the symmetric factors. With 25,000, 37,000 and 50,000 parameters the variational energy is -31895.09, -31965.68 and -31990.69 µHa per electron. Diffusion with the phase held fixed gives -31911.39, -31977.86 and -31996.36.

**What we use it for:** The source of a listed value. The gap between the two energies measures the amplitude error alone, and the fall of the fixed-phase energy measures the phase error.

**Watch out for:**

- The earlier note said that nothing in our tables matches. That is wrong: this cell is on the list.
- The fixed-phase energy still falls by 18.5 µHa in the last enlargement. The phases were therefore not converged, and the true ground state may be clearly lower (our inference).
- The comparison value in the paper, credited to Tanatar and Ceperley, is not for this cell as far as we can tell.
- Our own attempt here failed. A backflow state with open-shell determinants and many variants reached only -31878.8 ± 8.8, which is 112 above the listed value (log X-tri16-rs30-muse). That is even above the smallest network.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---|---|---|
| HEG2D/triangular_16_P_16_0_30, variational | -0.031990687(3) | -0.031990687 | 0, same source |
| Same, fixed-phase diffusion (not a variational score) | -0.03199636(7) | -0.031990687 | -0.0000057 |

**On our CPUs:** 500,000 K-FAC steps with 4,096 walkers, three attention blocks and four determinants. Copying the network is too heavy for 4 cores. What could be copied is the sign-changing or complex factor for each of a few determinants, which our failed attempt lacked: it used two determinants with one common positive factor (our reading of the log).

**Read:** nearly all, appendices included.

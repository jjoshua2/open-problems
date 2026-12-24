[row] 3D electron gas, 128 electrons at rs 110 and 200: the crystal energies are about 1% too low to be possible

### Row
r-HEG3D_sc_128_P_64_64_110-80a067ff and r-HEG3D_sc_128_P_64_64_200-a76ee7e3

### Instance
HEG3D/sc_128_P_64_64_110 and HEG3D/sc_128_P_64_64_200

### The row as QMBL shows it
-0.0071121(2) and -0.0040615(1) Ha per electron, VMC (MP-NQS), Pescia et al. (2024)

### What this is about
the energy is wrong

### What it should be
The rows agree with Table III of the paper (Gaussian orbitals), so the slip is in the source. Three checks say that no state of this cell gets that low. Energies below are in µHa per electron.

1. The same first author has new energies for the same cell (arXiv:2612.26837, Table S8): -7348.30 at rs 105 and -6493.64 at rs 120. With lengths in units of rs, rs² E(rs) is the lowest energy of T + rs V, so it is concave in rs, and the exact energy at rs 110 can't lie below the straight line between the exact ones at 105 and 120. Drawn through the new energies, that line passes rs 110 at -7039.6. The listed -7112.1 would need exact energies about 72 lower than the new states, and their variance puts those within 1 of the exact energy.

2. The energy of the crystal is known at these densities: the static energy of the lattice, the zero-point energy of the phonons that fit into the cell, and terms in 1/rs² (the anharmonic constant of W. J. Carr et al., Phys. Rev. 124, 747 (1961), and two numbers fitted to the new energies of 54 and 128 electrons).

| rs | Formula | arXiv:2612.26837 | Listed |
|---|---|---|---|
| 85 | -8926.7 | -8925.58 | |
| 100 | -7687.8 | -7686.86 | |
| 105 | -7349.2 | -7348.30 | |
| 110 | -7039.6 | | -7112.1 |
| 120 | -6493.9 | -6493.64 | |
| 150 | -5273.7 | -5273.62 | |
| 200 | -4023.2 | | -4061.5 |

3. The other energies of the same paper for these two problems fit in: -7009.5 and -3992.3 with fixed nodes, -7020.3 and -4002.3 with plane-wave orbitals.

The two values are too low by 72.5 and 38.3, that is by 0.0080/rs and 0.0077/rs hartree. An error in the Coulomb energy would look like this, but that is a guess.

Suggested: a flag on both rows until the authors confirm the numbers. The lowest variational rows would then be -0.0070203(1) and -0.0040023(2), from the same paper with plane-wave orbitals.

### Where the source says so (optional)
arXiv:2305.07240, Table III, column "MP-NQS (Gauss)"

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
Claude Opus 5.6 in Claude Code. Formula and table: https://github.com/jjoshua2/open-problems/tree/9bbef9037c19e6190e1dbe9fc71fe5e619a82241/research/record-book/gas3d (`crystal.py`, `neural_2026.csv`)

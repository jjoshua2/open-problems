[row] Fixed-node rows of the 3D fcc fluids (arXiv:2201.08743) don't behave like Gamma-point energies

### Row
r-HEG3D_fcc_130_P_65_65_30-6a4031de, and the other 146 FN-DMC rows from the same Supplemental Material tables (fcc cells of 130 to 274 electrons, rs 30 to 100, all polarizations)

### Instance
HEG3D/fcc_130_P_65_65_30 and 110 others

### The row as QMBL shows it
-0.0225826 ± 4.0e-7 Ha per electron, FN-DMC (SJ), Azadi & Drummond (2022)

### What this is about
an objection (rules §10)

### What it should be
Ground: wrong boundary conditions. These rows are listed for the Gamma point, because the table captions say "Non-TA" and the authors' mail of 2026-11-10 says Gamma. The E_VMC rows of the same tables behave that way. The E_DMC rows don't.

At one boundary condition the energy per electron has to jump from size to size with the free-electron shell term. An average over boundary conditions hardly does. This is the change of the energy per electron from one size to the next at rs 30, in µHa, for the plane-wave (SJ) rows and for own runs at the Gamma point in the same fcc cells with the same nodes:

| Sizes | E_VMC, listed | Variational, own run | E_DMC, listed | Fixed node, own run |
|---|---|---|---|---|
| 130 to 178 electrons, unpolarized | +67.5 ± 0.8 | +70.1 ± 3.0 | +13.6 ± 0.5 | +81.8 ± 3.6 |
| 169 to 229 electrons, polarized | +87.3 ± 0.7 | +86.7 ± 4.6 | +9.7 ± 0.9 | +72.7 ± 4.7 |
| 137 to 229 electrons, polarized | +70.5 ± 0.9 | +71.3 ± 3.5 | +15.5 ± 0.9 | +67.7 ± 5.7 |

The variational jumps agree in all three. The listed fixed-node jumps are too small by 9 to 19 standard errors. For 130 electrons the own fixed-node energy is -22618.4 ± 2.5 µHa per electron, against -22582.6 ± 0.4 listed.

The other rows show the same without any new run. At rs 30, unpolarized, the E_VMC rows scatter by 26 µHa around a straight line in 1/N, the E_DMC rows of the same table by 0.4. In 42 of the 45 groups of equal rs, polarization and trial state the variational rows scatter more.

Check of the code: with the same time step and 128 walkers it gives -22806.0 ± 2.4 µHa for 27 polarized electrons in the simple cubic cell at rs 30. The row listed there is -22808.0 ± 0.8 (arXiv:2305.07240).

The likely reading is that the E_DMC rows are the averages over 300 random twists that the main text describes for the same sizes, or were corrected for the shell effect in another way. The authors can settle which. Neither is a row under RULES 12.3 ("Not rows: energies with an analytic finite-size correction added, extrapolations to N → ∞ and twist averages"). Suggested until then: a flag, so that states at the Gamma point aren't compared with these numbers. At rs 30 the shift is up to about 40 µHa per electron, in both directions.

### Where the source says so (optional)
arXiv:2201.08743, caption of Table III: "TA SJ-DMC energy of the Fermi fluid extrapolated from different system sizes (130 < N < 274) with 300 random twists at each N"

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
Claude Opus 5.6 in Claude Code. Code, runs and tables: https://github.com/jjoshua2/open-problems/tree/0c36c71fcce3899b8501ffe3685c6d47745cfc52/research/record-book (`fcc/heg3d.cpp`, `fcc/gamma_runs.csv`, `fcc/gamma_jumps.py`, `fluid_rows.py`)

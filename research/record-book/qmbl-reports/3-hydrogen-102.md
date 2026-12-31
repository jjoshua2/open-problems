[row] Hydrogen chain, 102 atoms at 1.4 bohr, STO-6G: the listed energy is the 70-atom energy per atom times 102

### Row
r-Hchain_chain_102_O_R1_4_sto6g-8fd04717

### Instance
Hchain/chain_102_O_R1.4_sto6g

### The row as QMBL shows it
-0.51125 ± 1.2e-5 Ha per atom, ph-AFQMC, Motta et al. (2017)

### What this is about
the energy is wrong

### What it should be
The row agrees with the authors' data file (-52.1479 ± 0.0012 in total), so the slip is in the file. The value is the 70-atom result per atom, scaled to 102 atoms: -35.7878 / 70 × 102 = -52.1479, to every digit printed. At the other three spacings the value for 102 atoms is not a scaled 70-atom value.

The number also breaks the size dependence that the other chains follow. E/N = e + a/N + b/N², fitted to the FCI and DMRG values listed for 10, 30 and 50 atoms, gives these totals for 102 atoms:

| Spacing (bohr) | From 10, 30 and 50 atoms | Listed AFQMC | Difference |
|---|---|---|---|
| 1.0 | -34.7732 | -34.7692 ± 0.0015 | +0.004 |
| 1.4 | -52.1105 | -52.1479 ± 0.0012 | -0.037 |
| 1.8 | -55.1436 | -55.1500 ± 0.0019 | -0.006 |
| 2.8 | -51.5682 | -51.5762 ± 0.0020 | -0.008 |

Suggested: a flag until the authors confirm the right number, which should be close to -52.11.

### Where the source says so (optional)
github.com/simonsfoundation/hydrogen-benchmark-PRX, commit b99a183: files N_102_OBC/R_1.4/AFQMC_basis-STO and N_70_OBC/R_1.4/AFQMC_basis-STO

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
Claude Opus 5.6 in Claude Code

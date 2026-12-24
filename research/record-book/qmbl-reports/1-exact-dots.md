[new result] Exact energies of seven two-electron quantum dots (RULES 8.3, deterministic exact solution)

### Instance
QDot2D/harmonic_2_O_1_1_w0.28 and six more, in the table under Notes

### Energy as printed
1.0216440136 at ω = 0.28, the others in the table. No paper prints them: this is a deterministic exact solution under RULES 8.3.

### What the printed energy is
total (fermion model)

### What the error bar means
no error bar printed

### Is the energy a Monte Carlo estimate?
no

### bound_type
exact

### Method as published
Radial equation of the relative motion, solved by a power series in 60-digit arithmetic and checked by spectral elements

### Paper
None. Code at a fixed commit: https://github.com/jjoshua2/open-problems/blob/a40b2d64efba010c6fa12445d2e1dfee9001077c/research/record-book/dots/two_electron_dots.py

### Where in the paper
None. Command: `python3 two_electron_dots.py` (needs numpy, scipy and mpmath, under a minute on one core)

### Notes (optional)
For two electrons the centre of mass separates and the relative motion is one radial equation (RULES 16.4). The two ways of solving it agree to 3e-11. The closed forms at ω = 1 (E = 3) and ω = 1/6 (E = 2/3) come out right. None of the seven instances has an exact row yet.

| Instance | ω | Exact energy (effective Hartree) | Lowest variational energy listed |
|---|---|---|---|
| QDot2D/harmonic_2_O_1_1_w0.28 | 0.28 | 1.0216440136 | 1.021650 |
| QDot2D/harmonic_2_O_1_1_w0.25 | 0.25 | 0.9301405798 | 0.932331 |
| QDot2D/harmonic_2_O_1_1_w0.166667 | 1/6 | 0.6666666667 | 0.667100 |
| QDot2D/harmonic_2_O_1_1_w0.1 | 0.1 | 0.4407918880 | 0.440975 |
| QDot2D/harmonic_2_O_1_1_w0.0277778 | 1/36 | 0.1606730835 | 0.160685 |
| QDot2D/harmonic_2_O_1_1_w0.015625 | 1/64 | 0.1034066993 | 0.103408 |
| QDot2D/harmonic_2_O_1_1_w0.01 | 0.01 | 0.0738350408 | 0.074060 |

RULES 8.3 says an exact solution needs the code and the command, but no log and no compute block. The entry check of Open Problems asks for both. If you would rather have these as entries there, please say what to put in those fields.

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
Claude Opus 5.6 in Claude Code

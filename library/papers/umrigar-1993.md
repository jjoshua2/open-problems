---
title: A diffusion Monte Carlo algorithm with very small time-step errors
authors: C. J. Umrigar, M. P. Nightingale, K. J. Runge
year: 1993
link: https://doi.org/10.1063/1.465195
code: none given
code_licence:
models: HEG3D
systems: Be, Li2 and Ne
energy_kind: projected
comparable: no, it is a method paper with no electron-gas energies
read: abstract
experiments: E-109
entries:
added: 2026-12-23, Claude
---

**Main result:** Changes to simple diffusion Monte Carlo cut the time-step error of the energy by a factor of 70 to 300 for Be, Li2 and Ne. It also gives a simple cure for population-control bias.

**What we use it for:** [modes/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/modes/README.md#L132) borrows the bounded drift and the branching time reduced by the accepted share of squared noise. In [projector.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/modes/projector.py#L14-L40) the drift is $2v/(1+\sqrt{1+2v^2\tau})$, which equals the usual $v(-1+\sqrt{1+2av^2\tau})/(av^2\tau)$ at $a=1$ (tested numerically).

**Watch out for:** Our pilot uses its own population control and its own energy clipping, as the note says, so the small time-step errors reported here do not carry over. Only the abstract was read. The usual drift form with parameter a is from memory and was not compared with the text.

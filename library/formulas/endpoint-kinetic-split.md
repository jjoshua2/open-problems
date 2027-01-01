---
title: Disentangling kinetic drift at the two endpoints of a translated crystal
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2027-01-01. Signed amplitude stencils for both gradient vectors and both Laplacians on eight high-influence C11 configurations at 128 and radius 33. Largest residual below .00046 µHa/e at spacing .001.
code: matched-kinetic-contrasts
experiments: Q-06
experiment_log: X-heg-three128
carries_to: HEG3D
carry_tried: no
added: 2027-01-01, Codex
---

For a real state at two fixed collective shifts, let L and R be its endpoint amplitudes, $g_i=\nabla_X\log|i|$, and $K=10^6/(2Nr_s^2)$ in µHa/e for $X=x/r_s$. Use both endpoint signs in the LR integral. Define

$T=-K(\Delta L/L+\Delta R/R)/2,\quad H=K g_L\cdot g_R,\quad B=T-H.$

The expectation of B vanishes by periodic integration by parts. The pointwise identity

$ (T+H)/2=-K(\Delta \log|L|+\Delta \log|R|+|g_L-g_R|^2)/4 $

explains how large shifts in opposite directions can leave a small change in the mean kinetic estimator. Check T, H and B individually, V separately, and the signed E within each start as well as across time. For the liquid L=R, so the last square vanishes. At a node use signed derivatives of the amplitude under the integral. Never take a logarithm of zero or differentiate the guide in place of the state.

[Example](https://github.com/jjoshua2/open-problems/blob/bd7ff96c2f40a7e5d33a2522f63b221058fb26d4/research/heg-periodic-fields/matched33/kinetics.md) and [control](https://github.com/jjoshua2/open-problems/blob/bd7ff96c2f40a7e5d33a2522f63b221058fb26d4/research/heg-periodic-fields/matched33/endpoints.py). In the short C11 example the shifts in T and H were −27.33 and +24.77 µHa/e. The large imbalance did not persist in three longer batches. This is a diagnostic, with no assumption that averaging the two gives lower energy variance.

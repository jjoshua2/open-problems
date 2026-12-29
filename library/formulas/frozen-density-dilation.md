---
title: Dilation and kinetic covariance of a frozen electron gas trial
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Agreement of separate phase and gap reductions at all four densities. No claim for a refit.
code: selected-window-transfer
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

For a fixed dimensionless wave function in scaled coordinates $X=R/r_s$ let T and V be its kinetic and total Coulomb terms, in the same units per electron, at reference density parameter r. Keep the dimensionless cell and boundary phases fixed. The rescaled Hamiltonian gives

$$
s^2 E(s)=r^2T+rsV,\qquad
2\mathrm{cov}(T,V)=\mathrm{var}(E)-\mathrm{var}(T)-\mathrm{var}(V).
$$

The covariance relation is exact for a common signed denominator and the same deleted chains. It applies to the difference of independently estimated phases too. The zero $-r\Delta T/\Delta V$ uses the delta method. If the potential difference approaches zero that linear error bar is unreliable. Changing even the cusp with s breaks the fixed-trial assumption. See [independent 32-based forecasts](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/data/forecast.json) and the related [relaxed endpoint interpolation](phase-gap-endpoint-forecast.md).

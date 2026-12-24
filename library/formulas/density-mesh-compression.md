---
title: Gradient projection from the full density mesh to an interpolated subspace
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-24. Verified equality of the lifted log, gradient and trace at 20 points before training and checked normal equations and held-out finite costs on three 128-electron parents.
code: crystal-mesh-compression
experiments: Q-06
carries_to: HEG3D
carry_tried: no
added: 2026-12-24, Codex
---

Let $U$ be the dense scalar log amplitude and $f_i$ the coarse basis functions evaluated on the same large cell with the [interpolation rule](crystal-density-mesh.md). On training configurations, minimize $K\langle|\nabla(w^Tf-U)|^2\rangle$ with $K=10^6/(2Nr_s^2)$ in scaled coordinates and µHa/e. Writing $G_{ij}=\langle\nabla f_i\cdot\nabla f_j\rangle$ and $b_i=\langle\nabla f_i\cdot\nabla U\rangle$, solve $w=G^+b$. Constants have zero cost. The empirical metric here uses pinned samples.

Measure the actual energy change separately on disjoint configurations. For $\delta=w^Tf-U$ and fixed nodes, the new energy equals the signed translation average of $E_L+K|\nabla\delta|^2$ with an extra factor $\exp(2\delta)$ in numerator and denominator. The identity follows by integration by parts when the amplitude change is smooth and commutes with the projection. See [the solve](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/compress.py) and [the finite test](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/fit2.py#L18-L47).

Compression isolates sensitivity to the interpolation subspace. It cannot determine the best reoptimized energy in that subspace. In 3D a different star and interpolation geometry would be needed, our inference.

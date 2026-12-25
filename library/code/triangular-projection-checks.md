---
title: Bounded translation weights and independent chain errors
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/bounded.py
licence: Apache-2.0
models: HEG2D
formulas: stratified-signed-chain-errors, bounded-translation-anchors, translation-projected-energy, signed-kinetic-controls, scaled-coordinate-rs-transfer, plane-wave-hartree-fock-energy, bond-order-without-shared-electrons
tests: Paired translation changes with deleted-chain covariance. Independent occupation counts, Ewald splits, and a 60-degree rotation test for the full N=64 state.
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Use [bounded.sh](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/bounded.sh) on the saved primary crystal banks. The old and new estimators share pinned draws. Count their covariance. [uncertainty.py](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/uncertainty.py) preserves job mass in a stratified jackknife. [report.py](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/report.py) propagates energy and kinetic covariance into density predictions. [torus.py](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/torus.py) checks rotations and free finite shells. [order.py](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/order.py) separates charge order from disconnected angular contributions. [stein.py](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/stein.py) implements optional pinned zero-mean controls outside the signed ratio.

The two 64 twists are symmetry-related, so they give independent sampling of a common energy. The free energy difference at 128 cannot be subtracted as an interacting correction.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/bounded.py#L16-L119) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).

---
title: Frozen angular selection, direct transfer and scaled-energy forecast
kind: wavefunction
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/target.py
licence: Apache-2.0
models: HEG2D
formulas: frozen-density-dilation, two-window-angular-products, two-range-gradient-price
tests: Direct signed energies on eight jobs with chain-reduction replays and a separate follow-up of a start failure.
experiments: Q-06
experiment_log: X-heg-range-direct
added: 2026-12-29, Codex
---

[Selection](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/windows.py) uses 128/31 held-out data for the choice and transfers to two 32 cells without refitting. [Direct sampling](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/target.py) uses the pointwise gradient and trace of the selected 2,060 terms and the Refit guide. [Results](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/README.md) include the signed kinetic and time checks, the [longer warm-up](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/longstart.py), and the [dilation calculation](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/predict.py). Rebuild using the [staged commands](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/replay.md). A fresh run is needed for a changed state or cell.

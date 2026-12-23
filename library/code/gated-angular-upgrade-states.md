---
title: Frozen base with angular features and the 30-term gated block, 21 to 42 electrons
kind: wavefunction
origin: ours
author: Grok Bot, 30-term block after ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/tree/346dc6c633368475e043d4920df22d02e38c9b5b/qmbl-heg2d-42b20-upgrade
licence: Apache-2.0
models: HEG2D
formulas: angular-neighbor-features-2d, cross-width-and-four-electron-features-2d, gated-pair-dipole-quadrupole-block, singlet-pairing-determinant-2d
tests: gated block equal to explicit sums to 5e-15, wrap, exchange, translation and contact slopes on PRs 38, 40, 41 and 48, small compression rerun on 38 and 40 (Claude 2026-12-23); packaged state equal to its source on 16 configurations (PR 48)
experiments: E-092, E-093, F-096
added: 2026-12-23, Claude
---

**What it does:** four single-file states where the old base stays fixed and only linear amplitude coefficients are refitted.

| File | Cell | Extra |
|---|---|---|
| [#38](https://github.com/jjoshua2/open-problems/blob/8bf350343b417d6038f1da7d830580800996e9c5/qmbl-heg2d-21p30-upgrade/state.py) | 21 polarized, $r_s=30$ | three $m=0$ terms |
| [#40](https://github.com/jjoshua2/open-problems/blob/8b86c4ee36395220f4c52c29db08b415cf62f981/qmbl-heg2d-37p30-upgrade/state.py) | 37 polarized, $r_s=30$ | three $m=0$ terms |
| [#48](https://github.com/jjoshua2/open-problems/blob/346dc6c633368475e043d4920df22d02e38c9b5b/qmbl-heg2d-42b20-upgrade/state.py) | 42 balanced, $r_s=20$ | spin-split features |
| [#41](https://github.com/jjoshua2/open-problems/blob/4095a4d9d329d48fa43d557d7b7df9395f39caae/qmbl-heg2d-26b20-upgrade/state.py) | 26 balanced, $r_s=20$ | pairing determinant |

**How to use it:** `build(instance)` refuses other cells. To reuse the block elsewhere copy `_angular` and `_gate`. The 30 numbers `ang_center` act only through one constant, $c\cdot F_{\rm center}$, that places the argument of the gate. Keep it with the coefficients and refit it with them.

**Limits:** the gate grows like a logarithm and is no cap. The base of #41 is not the patunz file, see [gated-pair-dipole-quadrupole-block](../formulas/gated-pair-dipole-quadrupole-block.md). The largest block of work left here is the determinant: all four keep old nodes.

- 21P/rs20 (PR #46, 2026-12-23, Muse C-02): joint SR c3-18+ext45+gated angular30, base36 frozen; pooled paired gain 5.18+-1.22 uHa/e (48x48: 5.37+-1.48; fresh 24x48: 4.76+-2.19), anchored claim -0.046492220+-3.941e-06 Ha/e; pin heg2d-21p20-upgrade-20261223 @011410d, params sha256 0b68552a...; compression/export/parity gates pass, CI validate success.

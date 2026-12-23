---
title: Standalone 74- and 114-electron square states at rs = 30
kind: wavefunction
origin: ours
author: ChatGPT Codex layers, packaged by Grok Bot and Muse Spark
link: https://github.com/jjoshua2/open-problems/tree/00423fe7e3a3f188ba41baf820b65eace1799675/research/heg2d-crowd30/submission-crowd30
licence: Apache-2.0
models: HEG2D
formulas: rs30-square-outer-stack, gated-pair-dipole-quadrupole-block, crowding-term, plane-wave-jastrow-conventions
tests: log amplitude equal to the research code to 2.8e-12 (PR 146), export to the verifier format equal to 4e-13 (PR 141); wrap, exchange, translation and contact slopes on PRs 95, 141 and 147 (Claude 2026-12-23)
experiments: V-012, V-093, V-089, E-097, E-118
added: 2026-12-23, Claude
---

**What it does:** one file per entry, no imports from the research folder.

| File | Cell | Content |
|---|---|---|
| [#95](https://github.com/jjoshua2/open-problems/blob/b32df4cfd4311add9abeb2335fe654ba7eb54eb9/research/heg2d-ext30/submission-ext30/state.py) | 74 | four outer layers, Pade field |
| [#141](https://github.com/jjoshua2/open-problems/blob/00423fe7e3a3f188ba41baf820b65eace1799675/research/heg2d-crowd30/submission-crowd30/state.py) | 114 | four outer layers, three fields and crowding |
| [#146](https://github.com/jjoshua2/open-problems/blob/9b8000ba968a8c39308738c109662c271e4d9616/qmbl-heg2d-114-30-exchange/state.py), [#147](https://github.com/jjoshua2/open-problems/blob/ac868771d16990c33df6671a0f3fcec2644f5028/qmbl-heg2d-74-30-exchange/state.py) | 114, 74 | base and the no-fit three-electron layer |

They write $\mathrm{asinh}$ as $\log(z+\sqrt{z^2+1})$, because the export check of the verifier needs it (PR 95 text). Copy that trick.

**Packages folder (added 2026-12-23):**

| Folder | Cell | Content |
|---|---|---|
| [`packages/heg2d-74-rs30-crowding`](../../packages/heg2d-74-rs30-crowding/README.md) (this branch, from fork PR 4) | 74 | Gaussian-crowding state, `state.py` + `checkpoint.npz` (SHA-256 `924f3def…ee6b2`), checks and results |
| `packages/heg2d-114-rs30-crowding` at [`5bd055ea`](https://github.com/jjoshua2/open-problems/tree/5bd055ea3248b9979baeb5a33026d91796f53be4/packages/heg2d-114-rs30-crowding) (branch `claude/project-thread-lwwcl2-114`, fork PR 7, not yet on `research-index`) | 114 | crowding state, `checkpoint.npz` (SHA-256 `8ae54c82…5847`) |

**Current entries (2026-12-23):** Muse updated [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) at 1:42 PM ET on Dec 23, 2026 to the 74-electron crowding package; it now pins [`5807f04a`](https://github.com/jjoshua2/open-problems/tree/5807f04a560073aa17aff4590237a2e3e2ac4e59/research/heg2d-crowd30/submission-crowd74) `checkpoint.npz`. [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) now pins the 114-electron package's `.npz` at `5bd055ea` with the same state. The #95 row above is the older extended state (`b32df4c`).

**How to use it:** `build(instance)`, positions in bohr. Outer factors depend on coordinates in units of $r_s$.

**Limits:** weights for these cells only. For new work use the research versions, [mixed-outer-layer](mixed-outer-layer.md) and [three-body-patch](three-body-patch.md), which also have fast one-electron updates.

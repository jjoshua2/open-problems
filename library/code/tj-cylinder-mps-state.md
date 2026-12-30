---
title: Large matrix product state of a t-J cylinder or open rectangle as a sampled amplitude function, with an exact local-energy kernel
kind: tensor network
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems (branch claude-tj-6x16-sampled-20261225, folder research/tj-cylinder-mps, commit ecd57c600b4a75a86b7024c40c9228b24de9afe4)
licence: Apache-2.0
models: tJ
formulas: mps-energy-and-truncation-error
tests: exact sum over all configurations on a 4x4 cylinder and an open 4x4 cell; verifier operator on 6x16 (1.7e-13); logpsi-check against a separate numpy contraction (2.5e-14)
experiments: E-465, E-497
added: 2026-12-25, Claude
---

**What it does:** (results in log/2026-12-25-X-tj-6x16-sampled-Claude.md) the t-J version of [hubbard-cylinder-mps-state](hubbard-cylinder-mps-state.md). Spin-symmetric DMRG with block2, then a flax function that the verifier samples. On the 6x16 cylinder its exact contraction stops near 720 multiplets; this route took states with 1,800 and 2,400.

**How to use it:** `solve.sh` (saves every sweep), `export_tj.py`, `pack_tj.py`, `test_tj.py`, then `full.sh` for the first sampler and `second.sh` for the second. For another chain order use the `_any` files.

**Limits:**

- Nearest-neighbour hopping and exchange only, total spin 0, row-by-row order for `tj_mps.py`.
- Random starts can have zero amplitude. The function adds a slope far below the state that leads chains to it. Check with `start.py` on a new state.
- For a long solve use `solve_seg.py` (saves inside a sweep), and for the full runs `pair.sh` (research verifier, saved progress).
- The `_any` files are tested on an open 4x4 cell only.
- Not timed on a GPU. 56 ms per amplitude and 2.1 s per local energy on one core.

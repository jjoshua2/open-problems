---
title: Compare long chains with multiple short-chain fits and separate compression from measurement
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/7ee4fa998b3271dc16e3765e2f398b9a480ee8fb/research/hchain-length-holdout
licence: none found
models: Hchain
formulas: hchain-length-holdout
tests: Eight archived long-chain comparisons plus missing-row, duplicate, zero-error and mismatched-training checks
experiments: O-43
added: 2026-12-26, Codex
---

[Code and reproduction steps](https://github.com/jjoshua2/open-problems/tree/7ee4fa998b3271dc16e3765e2f398b9a480ee8fb/research/hchain-length-holdout) · [Method](../formulas/hchain-length-holdout.md)

Run `node holdout.js` from `research/hchain-length-holdout` with Node.js 18 or newer. The research scripts use no external packages. See the pinned README for expected outputs.

The equal average is exploratory. Common lengths within a spacing are related and the DMRG references have truncation and rounding error.

---
title: Bound the continuum energy of an even neutral open hydrogen chain with an all-pair dipole trial
kind: verifier
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/aaa7a053ae7fd2d29294c77ce70920a92644d5b4/research/hchain-spin-support
licence: none found
models: Hchain
formulas: hchain-spin-support
tests: Twelve blocks at R = 10 and 15 passed the moment recursion and a separate Poisson-tail evaluation
experiments: 
added: 2026-12-26, Codex
---

[Code and reproduction steps](https://github.com/jjoshua2/open-problems/tree/aaa7a053ae7fd2d29294c77ce70920a92644d5b4/research/hchain-spin-support) · [Method](../formulas/hchain-spin-support.md)

Run `node bound.js && node audit.js` from `research/hchain-spin-support` with Node.js 18 or newer. The research scripts use no external packages. See the pinned README for expected outputs.

A fixed-spacing upper relative to separated neutral atoms does not decide dissociation into other fragments. All five R=10 comparisons favor the earlier trials.

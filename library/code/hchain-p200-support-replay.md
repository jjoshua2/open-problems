---
title: Replay · Full support for a real spin singlet with many exact zeros
kind: tensor network
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/fd5d37a5cd2fa4d662ec1777619c7cd68ed7630d/research/hchain-p200-support
licence: none found
models: Hchain
formulas: hchain-p200-support
tests: Exact raising and norm checks through eight sites. H102 path counts, 3076 amplitudes on the bounded trial and 144 CPU trajectories.
experiments: O-43
added: 2026-12-26, Codex
---

`state.py` has separate entry points for the real state and bounded complex trial. Use `audit_amplitudes.py`, `reach.py` and `bridge_audit.py` for the structural checks. Follow `README.md` and `MIXING.md` for first entrance and endpoint diagnostics. The local-energy estimator remains unverified.

[Pinned source](https://github.com/jjoshua2/open-problems/tree/fd5d37a5cd2fa4d662ec1777619c7cd68ed7630d/research/hchain-p200-support) · [Formula](../formulas/hchain-p200-support.md)

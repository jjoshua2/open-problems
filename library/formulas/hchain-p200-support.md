---
title: Full support for a real spin singlet with many exact zeros
origin: ours
models: Hchain
status: derived
checked_how: Exact raising and norm checks through eight sites. H102 path counts, 3076 amplitudes on the bounded trial and 144 CPU trajectories.
code: hchain-p200-support-replay
experiments: O-43
added: 2026-12-26, Codex
---

On singly occupied sites, form alternating sets of size m and let k count down spins on the first. Multiply (−1)ᵏ/binom(m,k) by a strictly positive spin-independent charge weight and the basis reordering sign. Add the result in the imaginary direction with coefficient 2⁻²⁵⁰ for H102. Spin raising cancels within each pattern, and squared amplitudes add. Use u = Σ Qᵢ²/8 with prefix charges Qᵢ and the weight exp(−128u/(128+u)) to limit dynamic range. The change in the analytic Rayleigh quotient is quadratically small. A new complex trial requires its own energy checks.

[Derivation and evidence](https://github.com/jjoshua2/open-problems/tree/fd5d37a5cd2fa4d662ec1777619c7cd68ed7630d/research/hchain-p200-support) · [Replay](../code/hchain-p200-support-replay.md)

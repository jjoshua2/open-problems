---
title: Thin-margin miss risk for a queued entry
origin: ours
source:
models: HEG2D
status: derived
checked_how: recomputed for PRs 96/63/93 current heads, Muse, 2026-12-23
code:
experiments: N-02, Q-05
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
z=\frac{E_{\rm listed}-E_{\rm entrant}}{\sqrt{\sigma_{\rm entrant}^2+\sigma_{\rm listed}^2}},\qquad P(E_{\rm true}>E_{\rm listed})\approx\Phi(-z)
$$

**Symbols:** energies and sigmas in µHa/e; margin positive when entrant is lower.

**Holds when:** entrant estimate is unbiased Gaussian with honest sigma. It does not cover reweighting/ancestor bias, retrospective selection, or kinetic-identity mismatch, which dominated N-02. Maintainer re-measurement SE scales as sigma*sqrt(N_entrant/N_maintainer) only at equal per-sample variance.

**In the code:** research/n02-thin-margins/README.md on muse-n02-thin-margins-20261223 at f35b91f.

**Other problems** (our inference, not tested): any queued entry audit.

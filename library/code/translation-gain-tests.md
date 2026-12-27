---
title: Test size and density scaling of the signed crystal translation gain
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/projection_transfer.py
licence: Apache-2.0
models: HEG2D
formulas: scaled-coordinate-rs-transfer, translation-projected-energy, bounded-translation-anchors, paired-projection-normalization
tests: Exact ring counterexample, same-coordinate potential and covariance checks, Gaussian quadrature and transfer replay on Cross and eight Refit cells.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[projection_transfer.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/projection_transfer.py#L16-L108) compares pinned and projected polarized crystals. A 16-point ring gives a pinned minus projected potential of $1/34$ despite exact commutation with translations. The first floating-point commutator check narrowly [failed](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/ringRoundoff.txt) at absolute tolerance $2×10^{-15}$. The archived replay uses 32 machine epsilons. On common pinned configurations it checks the potential contrast against the signed weight covariance for both proposals. It uses the [frozen density transfer](../formulas/scaled-coordinate-rs-transfer.md) for kinetic and potential contrasts with their paired error.

[gainlaw.py](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/gainlaw.py#L18-L153) tests the [separable Gaussian limit](../formulas/translation-projected-energy.md). For fitted scaled site precision $a$ and $N$ particles, it integrates the center of mass factor to recover the ideal 2D gain $10^6 a/(2Nr_s^2)$ µHa/e and relative norm $Z_0=4/(Na)$ on primitive area $π$. The ordinary weight already includes $1/Z_0$. Divide the bounded weight mean by $Z_0$ for comparison. The two size predictions multiply the 64 gain by $1/2$ and $a_{128}/(2a_{64})$. The latter uses a fitted target parameter.

**How to use it**

From `research/heg-periodic-fields` on `codex/heg-cross-motion`, the [full panel](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/translationTransfer.json) requires ordinary and bounded crystal banks, manifests and fits for 128/31 Cross X0–5 plus R0/R1 at 64 and 128 across 30–33, both final twists. In a disposable copy with new output paths, run

~~~bash
source motion/env.sh
research_cpu motion/projection_transfer.py --panel --out work/motion/replay-transfer.json
research_cpu motion/gainlaw.py --out work/motion/replay-gainlaw.json
~~~

Both outputs are exclusive. The second command reads the **archived** `motion/data/translationTransfer.json` plus small day summaries and fits. It can run alone without banks. For a full rebuild, start with that output absent in the disposable copy and omit the first `--out`.

**Limits**

[Results](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/data/gainlaw.json) retain correlated estimates, the [64/30 failure](crystal-outlier-replay.md) and matched block errors. Norm ratios lack chain errors. The two sizes cannot establish asymptotic scaling.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

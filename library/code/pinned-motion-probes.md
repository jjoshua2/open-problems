---
title: Paired twist backflow training and exchange-arc controls
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex.py
licence: Apache-2.0
models: HEG2D
formulas: moving-node-force-window, exchange-path-node-motion, noisy-kinetic-metric-step, constrained-backflow-contact-slope
tests: Scalar controls kept 96 roots fixed. Joint steps shifted all 86 qualifying roots. Two fresh signed comparisons favored both joint steps over scalar updates. Direct balance and bridge splits retained warnings.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

On `codex/heg-cross-motion`, [flex.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex.py#L437-L535) fixes the 128/31 polarized Cross Fourier weights and fits short-range correlations and spatial parameters on X0–X2. Only the pinned density enters. The [radial basis](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex.py#L36-L59) keeps $r_c\delta p_{74}=3\delta p_{73}$ at polynomial cutoff $r_c$ using zero-based indices. This preserves the origin slope of the inherited displacement coefficient. Any existing contact error remains. Tie the two flow channels and require the residual fictitious spin terms to vanish.

From the HEG research root, after building the day and grid libraries and producing direct Cross banks, use Bash in a disposable checkout.

```bash
source motion/env.sh
for p in G C; do
  research_cpu motion/flex.py "mx$p"flex "mx$p"128r31X{0..2}1{0,1} \
    --stride 36 --amp-tag "mx$p"amp --half-tag "mx$p"half
done
research_cpu motion/node.py
```

Each phase used 16,416 training positions. Inspect the split-force agreement, doubled threshold, raw force and finite-step stress probes in the [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxGflexFlex.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxCflexFlex.json) summaries. [node.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/node.py#L78-L102) reads X0 draws 123 and 5870 per chain. The [record](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/node.json) gives path shifts, displacement estimates and masks. Zero amplitude-control shifts check the sign pipeline. Ten paths failed the conditioning filter. This probe tests the pinned nodal set. It cannot establish an energy gain.

The [signed comparisons](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.md) matched X3 to A0 and X4 to A1 with [1,024 positions per chain from each endpoint](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/replay.md#L96-L102), restoring translation for the crystal. The half step received no energy comparison. [Full versus scalar savings](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/flex_result.json) were +.083 ± .012 and +.075 ± .013 µHa/e in the two fluid repeats, +.196 ± .025 and +.156 ± .032 in the projected crystal. They include scalar compensation and differing step limits. The crystal gained more from the joint step. Direct A0/A1 fluid minus crystal was −.502 ± .284 µHa/e. The direct fluid kinetic residual was +11.08 ± 3.51. Retain [balance, start and time warnings](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex_result.md). Paired changes cannot set the uncertainty of the absolute energies.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)

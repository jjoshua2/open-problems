---
title: Pooling closed density triangles with paired translation and directional errors
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/starpool.py
licence: Apache-2.0
models: HEG2D
formulas: tilted-density-triangles, density-triangles, structure-factors-and-size-scaling, stratified-signed-chain-errors
tests: star.py self-test passed at 64 and 128. Pooled X0–X5 at 128/31 with 24 jobs and no missing chain IDs. Retained start warnings, including the primary crystal contrast at X5 twist 11.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

On `codex/heg-cross-motion`, [star.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/star.py#L130-L242) computes the power, distinct triplet and amplitude-weighted closure of three density waves. A turned, shorter equilateral triangle with radius $\sqrt{3}/2$ times the Bragg radius is a second common scale on both tori. The primary diagnostic is `starMinusTilted.triplet`. Use the [exchange and angular controls](../formulas/tilted-density-triangles.md).

From the HEG research root with direct day banks, matching job and model JSONs and the bounded crystal shifts, run

```bash
source motion/env.sh
research_cpu motion/star.py --selftest
research_cpu motion/starpool.py --generate --n 128 --rs 31 X{0..5}
```

[starpool.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/starpool.py#L29-L131) builds missing full-length marginals and a paired crystal contrast. Ordinary and bounded marginal files alone lack the covariance. With complete compact results omit `--generate`. For matched Refit use stages `R0 R1`. Keep Cross and Refit separate. [Pooling](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/starpool.py#L133-L216) gives each independent stage and twist equal weight. A closure ratio is computed within a job before averaging. Repeated triangles and alternate projection proposals on shared coordinates count once. Compare the fluid minus crystal result to each twist separately.

For paired estimates $A,B$ use $2\operatorname{Cov}(A,B)=\operatorname{Var} A+\operatorname{Var} B-\operatorname{Var}(A-B)$ with common deletions. This covers star versus tilted and conventional versus bounded crystal. The fluid cancels when differencing the two gap estimates. Inspect the signed normalization, closure denominator, chain IDs, block errors and stage sensitivity. The two-stage spread has one degree of freedom. A cell-aligned signal can reflect the determinant or torus. It cannot establish melting or a hexatic phase by itself.

[Cross at 128/31](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/starpool128r31X0X1X2X3X4X5.json) used 2,359,296 draws. In units of $10^{-6}$, the equal-twist star-minus-tilted triplet was 39.08 ± 1.34 for the fluid and 15,541.9 ± 20.7 for the projected crystal. Their difference was −15,502.8 ± 20.7, with block SE bound 20.3. Bounded minus conventional crystal was −5.28 ± 8.52 on the paired draws. The fluid leave-one-stage range was 38.85 to 39.67. Start warnings include X5 twist 11 for the conventional crystal triplet contrast. The block bound combines per-job maximum block SEs in quadrature and cannot exclude slower modes. Only X at one size and density has this pooled test.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)

**Across the panel.** [sizecheck.py](https://github.com/jjoshua2/open-problems/blob/5ebde530caa379eb875276abcc419bd132af7144/research/heg-periodic-fields/motion/sizecheck.py) takes the eight complete R0/R1 pools and their corresponding energy reports. It checks job names, IDs, costs in draws, twist means and SEs. For positive amplitudes $A_N$ it computes $p=\log_2(A_{64}/A_{128})$ with independent errors propagated through the logarithm. The [descriptive exponents](https://github.com/jjoshua2/open-problems/blob/5ebde530caa379eb875276abcc419bd132af7144/research/heg-periodic-fields/motion/data/sizecheck.json) for the first-star minus tilted triplet range from 2.24 to 2.45 for the fluid and .135 to .173 for the crystal. Only two sizes were tested. Use bounded shifts for this comparison. The ordinary 64/30 crystal estimate has a weight failure.

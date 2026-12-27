---
title: Explain extreme signed translation weights with three bounded factors
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-27. Replayed a 64/30 twist 11 R1 crystal row, matched the signed weight and cap fraction, and checked energies with a second evaluator.
code: crystal-outlier-replay
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

For the conventional [translation proposal](translation-projected-energy.md), evaluate the real trial at displacements $-h/2,0,h/2$ from a common midpoint. Call the signed amplitudes $L,M,R$. In coordinates scaled by $r_s$ bohr let $A$ be primitive area, $N$ particle count and $a$ the fitted Gaussian precision. For a wrapped Gaussian displacement $h$ with per-axis variance $\sigma^2=2/(Na)$, let $g$ be its density relative to uniform cell measure. Define $Z=2\pi\sigma^2/A$, shift density $q=0.97g+0.03$, anchor mass $D=0.04(L^2+R^2)+0.92M^2$ and stored weight $w=LR/(ZqD)$.

With $S=L^2+R^2>0$, the fraction of the largest possible bound factors exactly,

$$
0.03\cdot0.08\,Z |w|=
\frac{0.03}{q}
\frac{0.04 S}{D}
\frac{2|LR|}{S}.
$$

Each factor lies in $[0,1]$. Large values require a shift dominated by the uniform branch, a suppressed midpoint and comparable endpoint magnitudes. If both endpoints vanish the product weight is zero wherever $D>0$. Keep the sign in every estimate. Compare the [bounded joint proposal](bounded-translation-anchors.md) at this geometry against $Zw$ to use consistent normalization.

For the signed energy mean $E=\sum_j w_j e_j/\sum_j w_j$ in µHa/e, row $i$ has signed share $p=w_i/\sum_j w_j$. With nonzero denominators, the change on omission is $-p(e_i-E)/(1-p)$. This algebraic sensitivity licenses no data deletion. [Factor and bound assertions](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/outlier.py#L53-L94), [sensitivity](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/outlier.py#L140-L184), [replay and failed overlap](../code/crystal-outlier-replay.md).

**Other problems** (our inference). For the same mixture in HEG3D use $(2\pi\sigma^2)^{3/2}$ divided by the signed state's primitive volume for $Z$. Check translation signs before folding.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

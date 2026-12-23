---
title: Overlap, off-diagonal energy and best mix of two states from samples of both
origin: standard
source:
models: HEG2D, HEG3D
status: checked
checked_how: 2026-12-23 Claude. Rederived, then compared line by line with joint/bridge2.py. Overlap, off-diagonal energy, second energy and norm ratio agree with exact sums in a 40-state toy problem with sign changes, to 1e-15.
code:
experiments: E-153, E-152
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: no
added: 2026-12-23, Claude
---

Take equal numbers of samples from $\psi_a^2$ and $\psi_b^2$. Let $\ell=\log|\psi_b/\psi_a|$ and let $s=\pm1$ be the sign of $\psi_b/\psi_a$. $\langle\cdot\rangle$ is the plain average over both sets, each with weight one half. Find c from

$$
\langle W\rangle=\tfrac12,\qquad W=\frac{1}{1+e^{c-2\ell}},\qquad P=1-W .
$$

Then $c=\log(\|\psi_b\|^2/\|\psi_a\|^2)$ and, for normalized states,

$$
O=\langle a|b\rangle=2\langle s\sqrt{WP}\rangle,\qquad
K=\langle a|H|b\rangle=\langle s\sqrt{WP}\,(E_{L,a}+E_{L,b})\rangle,
$$

$$
E_a=2\langle P\,E_{L,a}\rangle,\qquad E_b=2\langle W\,E_{L,b}\rangle .
$$

The mix $(1-t)\,a+t\,b$ has energy

$$
E(t)=\frac{(1-t)^2E_a+t^2E_b+2t(1-t)K}{(1-t)^2+t^2+2t(1-t)O}.
$$

**Symbols:** $E_{L,a}=H\psi_a/\psi_a$ at the same point. The best t follows from the 2 by 2 eigenvalue problem with these numbers.

**Holds when:** both states are real and have the same symmetry. Works when the nodes differ, unlike reweighting by a positive factor. K is averaged over both orders, so it needs H to be Hermitian on the two states, including at the nodes.

**Why use it:** it gives a fair comparison of two trial states without trusting either sample set alone, and shows whether mixing them is worth a second evaluation. In E-153 an equal mix helped in some cases and lost in others, so t should be checked.

**In the code:** [bridge2.py lines 3 to 24](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/bridge2.py#L3-L24). It solves for c again in every leave-one-chain-out replicate, which matters for the error bar. It subtracts a constant from the energies first to avoid rounding loss.

**Other problems** (our inference, not tested): model-independent, and useful for stripe states of different period whose samples hardly overlap.

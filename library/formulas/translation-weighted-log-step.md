---
title: Positive amplitude energy change with signed translations and a parent guide
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Checked on a signed torus toy, translated endpoints, fresh direct paths and repeated held-out chains.
code: angular-fit-panels, angular-savings-grid
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

With scaled coordinates let $K=500000/(N r_s^2)$ in µHa/e, $E_0$ the original endpoint-averaged local energy, $g_l,g_r$ the endpoint log gradients, and w the signed importance weight. For a translation-invariant real periodic log change J common to both endpoints, integration by parts gives

$$
 E_J=\frac{\langle w e^{2J}(E_0+K|\nabla J|^2)\rangle_0}{\langle w e^{2J}\rangle_0},
 \quad E_{J,\rm local}=E_0-K[\Delta J+(g_l+g_r)\cdot\nabla J+|\nabla J|^2].
$$

The first expression is an expectation identity. The two local columns can fluctuate differently. On J-sampled paths for an alternative log increment A from the same parent, use $w e^{2(A-J)}$ with $E_0+K|\nabla A|^2$. The displacement must leave J invariant and the underlying integration by parts must have no boundary term. This does not justify one-sided reweighting between unrelated nodes.

With proposal anchors b and guide $F_b=1+|\nabla\log|\psi_{0,b}||^2/(3N)$, include F in **every** term of the conditional [anchor denominator](guided-translation-anchors.md). The common exponential cancels. [Direct implementation](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/full.py#L85-L215), [path comparison](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/overlap.md). For other spatial dimensions the same integration argument should apply when the measure and boundary conditions match, our inference.

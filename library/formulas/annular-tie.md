---
title: A radial extension with zero value and slope at contact
origin: ours
source:
models: HEG2D
status: derived
checked_how: Matrix transpose identity and directional finite differences on 24 configurations for a 21-electron liquid
code: annular-training
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Let $t=2r$ for pair distance $r$ in $r_s$ units, $B$ the centered unit cubic B-spline and $F=(1-(r/r_c)^2)_+^3$ a smooth envelope at cutoff $r_c$. The two extra radial features are $g_0=FB(t)$ and $g_1=F[B(t-1)+B(t+1)]$. Retain one combination
$$D=g_1-g_0/2.$$
It vanishes at contact since $B(0)=2/3$ and $B(1)=1/6$. Evenness forces $D'(0)=0$. Thus the feature is $O(r^2)$ and $D\mathbf r$ is $O(r^3)$ near contact. Centered scalar moments use the corresponding difference of the fixed centers. Other neighbours still act on a close pair. There is no general guarantee that its kinetic energy stays bounded near a node.

For a reduced feature vector $g'=Tg$ with first row $(-1/2,1,0,\ldots)$, pull a quadratic form $M$ back as $T^\top M T$. If the packed coefficients count each product once, a unit $D^2$ gives $(1/4,-1,1)$ for $(g_0^2,g_0g_1,g_1^2)$. Use the same expansion on each constrained tensor axis and its transpose on the parameter derivatives. This keeps the [original evaluator](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py#L149-L161) unchanged.

The extension to 3D with a radial basis of the same type is our inference.

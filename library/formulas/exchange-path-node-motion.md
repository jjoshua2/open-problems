---
title: Probing spatial zeros along an exchange arc with a signed local slope
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-26 to 2026-12-27. Compared old, amplitude-only, half and full updates on 96 exchange paths at 128/31. Bisection and a local signed-amplitude displacement both detected the full update on 86 selected regular paths.
code: pinned-motion-probes
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

Take a real pinned fermion amplitude $\psi_j$ and an initial configuration $X(0)$ where it is nonzero. Exchange two like-spin particles by taking their positions to
$m\pm[d\cos(\pi t)+d_\perp\sin(\pi t)]$, $0\le t\le1$. Here $m$ is their midpoint, $d$ half their initial difference and $d_\perp$ a 90° rotation of $d$. Keep the other particles fixed. Use continuous Cartesian coordinates and account for boundary signs if wrapping. Antisymmetry makes the endpoint ratio −1.

Bisect a sign bracket for each trial to obtain $t_j$. At the old root $t_0$, use

$$
R_j(t)=\psi_j(X(t))/\psi_j(X(0)),\qquad
\delta_j=-\frac{R_j(t_0)}{R'_j(t_0)}.
$$

If a nearby zero is simple and the derivative stays away from zero, Taylor expansion gives $t_j-t_0=\delta_j+O((t_j-t_0)^2)$. Both displacements are fractions of the half turn. A nonzero new amplitude at an accurately located old zero tests the nodal set directly. Bisection may follow different crossings when there are several roots. Do not infer topology or energy from the shift count.

[Probe](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/node.py#L12-L75) uses 32 bisections, centered slopes at $2\times10^{-6}$ and half step, and separate endpoint normalizations. [Results](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/node.json) kept 23 and 21 fluid paths and 21 and 21 crystal paths at twists 10 and 11. All passed the two full-step displacement thresholds of $10^{-6}$. The positive scalar control kept every root within $4\times10^{-10}$. Ten paths failed the old-state filters. They required minimum separation above .3 in scaled units at the old root, absolute normalized slope above $10^{-6}$ and relative slope discrepancy below $10^{-4}$. These are selected paths through pinned configurations, with no test of the translation-projected nodes.

[Separate paired energy tests](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/flex_result.json) favored the joint over the scalar step by .079 ± .009 in the fluid and .176 ± .020 µHa/e in the projected crystal. The amplitudes and trust limits also differed. These changes cannot isolate the energy contribution of the shifted zeros.

Our inference for HEG3D is to use a transverse axis away from other coincidences and repeat with a second axis.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)

---
title: Crossover form for the motion-amplitude interaction at high density
origin: ours
source:
models: HEG2D
status: derived
checked_how: local exponent derived and table recomputed in own code; scored against archived 42/rs1 pooled 2593+-115 (power z +5.57, crossover z -0.77) and rs8 slope 1.142+-0.096 (crossover alpha 1.281, z 1.45), by Muse, 2026-12-23
code:
experiments: O-13, F-100
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

$$
I=253.198\,\frac{x^{3/2}}{1+0.694804\sqrt{x}}\ \text{µHa per electron},\qquad x=\frac{10}{r_s},\qquad
\alpha\equiv\frac{d\log I}{d\log x}=\frac32-\frac12\frac{u}{1+u},\quad u=0.694804\sqrt{x}
$$

**Symbols:** $I$ is the motion-amplitude interaction saving defined on [motion-amplitude-interaction-law](motion-amplitude-interaction-law.md). $\alpha$ is its local density exponent. $\alpha=4/3$ at $u=1/2$, i.e. $r_s=19.31$; $\alpha\to3/2$ at low density and $\alpha\to1$ at high density.

**Holds when:** same plain trial family as the 4/3 law. It is a two-parameter empirical form, not derived. At $r_s\ge10$ it differs from $150x^{4/3}$ by under 0.5%, so only high density can separate them: power is above crossover by 29.0% at $r_s=1$, 15.7% at 2, 10.0% at 3, 4.6% at 5. A 3-sigma decision needs SE at most 5.2% at $r_s=2$ (archived 42/$r_s1$ pooled SE was 4.4%, so feasible) and 1.6% at $r_s=5$ (not feasible at current precision).

**Locked predictions, 42 electrons, before new sampling (O-13):** $r_s2$: 1108.6, band [1019.9, 1197.2], kill outside [975.5, 1241.6]; $r_s3$: 679.3, band [624.9, 733.6], kill outside [597.7, 760.8]; $r_s5$: 361.2, band [332.3, 390.1] (power value 378.0 is inside, so $r_s5$ cannot decide). Bands are plus/minus 8%.

**Watch out:** the measured $r_s8$ local slope $1.142\pm0.096$ sits below both laws (crossover $\alpha=1.281$, $z=1.45$; 4/3, $z=1.99$), so the slope does not confirm the crossover.

**In the code:** research/o13-crossover/crossover.py on branch muse-o13-crossover-20261223 at `1c67d0d62993f94aea5fd8087173a71fcc07bb1e`.

**Other problems** (our inference, not tested): a 3D analogue would need its own two parameters fitted at high density; the exponent limits 1 and 3/2 are properties of this form, not of the gas.

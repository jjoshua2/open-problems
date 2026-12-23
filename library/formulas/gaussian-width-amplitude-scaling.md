---
title: Gaussian width and amplitude scaling with N and rs
origin: ours
source:
models: HEG2D
status: derived
checked_how: width algebra re-derived; quadratic mode model with ideal/RPA S(q) over N=26..114, rs=10..100, two weightings, by Muse, 2026-12-23 (O-14)
code: mapped-state-adapter
experiments: O-14, V-038, V-039, F-051
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

$$
\frac{\text{width}}{r_s}=\sqrt{\frac{N}{4\pi b}},\qquad
b=\frac{N}{26}\ \Rightarrow\ \text{width}=1.438\,r_s,\quad
q_{\rm char}=4\sqrt{\frac{\pi b}{N}}=1.390
$$

$$
a=(1-1/S)p,\quad 1/S=\sqrt{S_0^{-2}+8r_s/q^3}\ \Rightarrow\
\alpha(r_s)\approx\alpha(50)\sqrt{r_s/50},\quad \alpha\ \text{independent of }N\text{ at }b=N/26
$$

**Symbols:** $b$ Gaussian width parameter in fractional coordinates
($U_b$ in [gaussian-density-field](gaussian-density-field.md)); $q=k r_s$;
$S_0$ ideal 2D structure factor; $a,p$ amplitude/displacement mode
coefficients ($a=-2\alpha e^{-t}$, $p=(t/4)e^{-t}$, $t=|q_{\rm int}|^2/4b$);
$\alpha(50)=1.1156$ tuned at 26 electrons, rs 50 (V-039). 1.438 is
$\sqrt{26/4\pi}$, not a universal constant.

**Holds when:** ratios only, normalized at 26/50; model $S$ is RPA/ideal,
a reference state's measured $S$ differs (V-038). In the model,
$\alpha_{\rm opt}$ at $b=N/26$ is N-independent to 0.2% and
$\alpha(50)\sqrt{r_s/50}$ captures >=99.3% of quadratic gain, rs 10-100.
At $b=1$, $\alpha_{\rm opt}$ grows 3.2x by N=114 and constant $\alpha$
captures 53% — the amplitude-coefficient side of F-051. Falsifiable:
refit $\alpha$ at 74/30 with $b=74/26$; predicted $0.864$, kill outside
[0.65, 1.1].

**In the code:** `research/o14-gaussian-width/o14.py` on branch
`muse-o14-gaussian-width-20261223` at `4631d8fa8b274fdcf7c9863c68935ebd28dcb34c`.

**Other problems** (our inference, not tested): in 3D the same algebra gives
width/$r_s\propto N^{1/3}/\sqrt b$, so fixed-$r_s$ width needs
$b\propto N^{2/3}$; the $\sqrt{r_s}$ amplitude scaling should be re-derived
with the 3D RPA $1/S=\sqrt{S_0^{-2}+\text{const}\,r_s/q^4}$.

---
title: Interaction of a short-range change with a charge change through the pair hole
origin: ours
source: bulutay-2002
models: HEG2D
status: mismatch
checked_how: MODES.md line 74 prints 10^6/(2 pi r_s^2); derivation and the code (liquid.py conditional) both give 10^6/(pi r_s^2). With g = 1 and S = 1 the code returns 6.655119, equal to the exact Fourier sum. The published numbers come from the code and stand, by Claude, 2026-12-23
code: hnc-charge-proxy
experiments: E-064, F-076
added: 2026-12-23, Claude
---

$$
I_{BW}\simeq-\frac{10^6}{\pi r_s^2}\int g(z)\,\nabla W(z)\cdot\nabla B_{\rm scr}(z)\,d^2z,\qquad
\hat B_{\rm scr}(q)=\hat B(q)+(S(q)-1)\,\widehat{B'}(q)
$$

**Symbols:** $z$ in units of $r_s$. $B$ and $W$ are pair functions, summed over pairs $i\lt j$ in $\log\Psi$, one a charge-shell change and one a short-range change. Their transforms use density times the integral, $\hat B(q)=\frac1\pi\int B\,e^{-iqz}d^2z$, which is $N$ times the usual cell coefficient. $g$ and $S$ are the pair distribution and structure factor. $I_{BW}$ is the mixed saving in µHa per electron. The code returns three versions of the screening: none, $B'$ from $g\nabla B$, and $B'=B$. The forecasts use the last.

**The mismatch:** the note writes $2\pi$ in the denominator. The mixed saving is $-2K(B,W)$ with $K=\frac{10^6}{2\pi r_s^2}\int\nabla B\cdot\nabla W$ for $g=S=1$, so the prefactor is $\frac{10^6}{\pi r_s^2}$. Anyone who codes the printed line gets half the answer.

**Where $g$ and $S$ come from:** a periodic HNC loop on the balanced or polarized charge Jastrow, with the exchange hole put in as an effective pair potential:

$$
c=V+\mathcal F\left[g-1-\log g\right],\qquad S=\frac1{1-c},\qquad g=1+\mathcal F^{-1}[S-1]
$$

$$
\hat V=2\hat u_c+1-\frac1{S_0}+\mathcal F\left[\log(1+h_0)-h_0\right]
$$

Here $h_0$ is the ideal exchange hole. Backflow and three-body terms are left out, and so are conditional triplets.

**Holds when:** it is used for the sign and rough size of a mixed term. At 29 and 37 electrons, $r_s=25$, it gave -3.05 and -1.88 where -3.89 ± .31 and -2.40 ± .29 were measured (E-064). A diagonal estimate had the wrong sign.

**In the code:** [liquid.py conditional](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/liquid.py#L85-L105), [liquid.py solve](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/liquid.py#L6-L53); note [MODES.md line 74](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/MODES.md#L74).

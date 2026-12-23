---
title: One response direction for all charge-shell changes
origin: ours
source: 
models: HEG2D
status: derived
checked_how: derivative re-derived; own implementation gives the four published forecasts (-59.63, -60.41, -48.91, -81.68) and the 12 reduced errors of the note from the stored response matrices, by Claude, 2026-12-23
code: collective-oscillator
experiments: E-069, E-070, E-085, F-076
added: 2026-12-23, Claude
---

$$
\delta(M,A,I)\simeq(1,-1,0)\sum_{K_+}\chi_q\,\delta b_q,\qquad b_q=N\,\delta p_q
$$

$$
\chi_q=\frac{10^6}{N}\left(\frac{q}{r_s}\right)^2\left[\mathcal L(j)-\mathcal L(j^2)\right],\quad
\mathcal L(t)=\frac t2\left[\left(\frac{v}{1+t(v-1-F)}\right)^2-1\right],\quad j=\left(1+\frac h8\right)^{-8}
$$

**Symbols:** as in [collective-oscillator-costs](collective-oscillator-costs.md), with the full $\phi(h)$ in $F$. $\delta p$ is a change of the checkpoint shell coefficient (one per $\pm\mathbf k$ pair).

**Why this direction:** to first order in small $h$ and $F$, $\partial_bM=-wh(1-S)$ and $\partial_bA=-wFS$ with $w=10^6q^2/(Nr_s^2)$. Because $F\approx-h(v-1)$, these nearly cancel. The interaction starts one order later, $\partial_bI=-whFS(1-3S)$.

**Cheapest change for a wanted $\delta M$:** $\delta b=\delta M\,K^{-1}\chi/(\chi^TK^{-1}\chi)$ with $K_q=w_qS_q$. This is the smallest step in a kinetic norm. It is not an energy minimum.

**Holds when:** nodes, spin and motion are fixed. Relative error of the row against sampled response matrices is 6 to 18 % on 12 closed-shell cells at $r_s$ 8 to 25. The worst ones are the densest ($r_s=8$, 18 %; $r_s$ 10 and 14, 14 %).

**Fails for:** the net saving. What is left after the cancellation is resolved in the data and can be as large as the net itself. It says nothing about changing the spin populations, since that also changes the determinant (F-076).

**In the code:** [charge_response.py susceptibility](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/charge_response.py#L8-L16), [charge_response.py cheapest](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/charge_response.py#L22-L27). The finite-step version is `centered` in [spin_response.py theory](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/spin_response.py#L7-L35).

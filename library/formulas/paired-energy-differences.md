---
title: Paired energy differences and their error bars: jackknife over chains, forward and reverse, two-bank bridge
origin: standard
source:
models: HEG2D, HEG3D, all VMC
status: checked
checked_how: bridge gain and its zero-mean control exact on a 1D toy with nodes in different places; jackknife error within 3 percent of the true spread over 3000 synthetic sets of 20 chains; tested numerically by Claude, 2026-12-23; code factor sqrt(B-1) times the population spread confirmed
code: paired-bridge-estimators, heg-cpu-sampler
experiments: E-005, V-089, V-002, E-153, V-105, E-116
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: no
added: 2026-12-23, Claude
---

$$
\hat\Delta=\frac{\sum_ba_b}{\sum_bn_b}-\frac{\sum_bA_b}{\sum_bw_b},\qquad
\mathrm{SE}=\sqrt{\frac{B-1}{B}\sum_{b=1}^B\left(\hat\Delta_{(-b)}-\overline{\hat\Delta_{(\cdot)}}\right)^2}
$$

Bridge between two states with one bank of samples from each, equal mass, $r=\psi_1/\psi_0$ signed:

$$
\beta=\frac{r^2}{z+r^2},\quad\alpha=1-\beta,\quad z:\ \langle\beta\rangle_{mix}=\tfrac12,\qquad
E_0-E_1=2\langle\alpha E_0^L-\beta E_1^L\rangle_{mix}
$$

$$
0=2\langle\mathrm{sign}(r)\sqrt{\alpha\beta}\,(E_1^L-E_0^L)\rangle_{mix}
$$

**Symbols:** $b$ runs over $B$ independent chains. $a_b,n_b$ are the energy sum and weight of the reference in chain $b$, $A_b,w_b$ those of the new state on the same samples. $\hat\Delta_{(-b)}$ leaves chain $b$ out of every sum, and everything that is fitted on the same data (normalization $z$, centers) is solved again. For two banks, add the two variances.

**Holds when:** chains are independent and long compared with their memory. Report three numbers with each difference: weight efficiency $\langle w\rangle^2/\langle w^2\rangle$, the largest share of one chain, and the split between starts and between halves. The weights in the bridge are bounded, but the local energies are not, so near moving nodes the error can still be too small. The error covers sampling only: not selection, not trial bias, not poor mixing.

Overlaps, off-diagonal energies and mixtures from the same bridge are in [two-trial-bridge](two-trial-bridge.md).

**Forward and reverse.** Forward reweights samples of the old state, reverse samples the new state and reweights back. They use different banks, so their mean has SE $\tfrac12\sqrt{s_1^2+s_2^2}$. Forward, reverse and direct from the same two banks are not three measurements. The last line above has mean zero by Hermiticity, so it can be added as a control.

**In the code:** single bank [theory.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/theory.py#L81-L90), bridge [joint/bridge2.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/bridge2.py#L3-L24) and [winding/bridge_r.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/bridge_r.py#L4-L28), which also handles guide weights.

**Other problems** (our inference, not tested): model-independent: it only needs saved configurations and both log amplitudes.

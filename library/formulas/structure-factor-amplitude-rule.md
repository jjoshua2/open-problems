---
title: Amplitude that keeps the density fluctuations when a mode is moved
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: re-derived; the first-order response agrees with an explicit map of 20,000 random 26-electron configurations within 6% for moves of 1 to 2%. Compared with structure_power.py line 24 and design_multi.py lines 23 to 32 (there the covariance of the log weight is divided by 4).
code: 
experiments: V-037, V-038, V-040, V-041
added: 2026-12-23, Claude
---

Move with $y=x+\sum_mp_m\nabla F_m/|k_m|^2$ and multiply by $e^{\sum_ma_mF_m(x)}$, where $F_m$ is the mean of $|\rho_k|^2/N$ over a shell. To first order the mean powers change by

$$
\delta\langle F\rangle=KD^{-1}p+2C\,(a-p),
$$

so keeping them fixed needs

$$
a=\left[1-\tfrac12C^{-1}KD^{-1}\right]p .
$$

For independent Gaussian modes $C=S^2$ and $K=2DS$, which gives the simple rule

$$
a_m=\left(1-\frac{1}{S_m}\right)p_m .
$$

**Symbols:** $S_m=\langle F_m\rangle$ under the state being moved, $C$ the covariance of $F$, $K_{mn}=\langle\nabla F_m\cdot\nabla F_n\rangle$, $D$ diagonal with $|k_m|^2$, $k$ including $2\pi$, fractional coordinates. The $-2Cp$ comes from the Jacobian, since $\Delta F_m=-2|k_m|^2(F_m-1)$.

**Holds when:** small moves. The simple rule ignores coupling between modes and higher harmonics. It is a good starting point, not the energy optimum: refitting $a$ for the energy at the same displacement still gains a little (V-041).

**In the code:** [simple rule](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-spin-charge/structure_power.py#L14-L27), [coupled rule](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-multiscale/design_multi.py#L14-L40).

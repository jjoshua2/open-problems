---
title: Scaling the added backflow layer with density and size
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: algebra redone (the electron number cancels and the power 3/2 follows from the assumed square root). Constants compared with state_transfer.py lines 13 to 27 and state_response.py line 24. The exponent itself is an assumption, not a measurement. replay.py, response.py and profile_time.py in HEG2D-density pass.
code: mapped-state-adapter, spectral-capped-adapter
experiments: V-048, V-049, V-050, F-051, F-052, F-053, E-048
added: 2026-12-23, Claude
---

$$
\kappa(N,r_s)=5382.305\,\frac{N}{26}\sqrt{\frac{r_s}{50}},\qquad
\tau(r_s)=\frac{L^2}{2\kappa}=18.9698943\left(\frac{r_s}{50}\right)^{3/2}\ \text{Ha}^{-1},\qquad L^2=\pi N r_s^2 .
$$

The field keeps its range in units of $r_s$, not of the box: every Gaussian exponent and the fractional displacement squared pick up $N/26$,

$$
G_b(d)=\exp\left[-4\pi^2 b\,\frac{N}{26}\,|d|^2\right]=\exp\left[-\frac{4\pi b}{26}\left|\frac{R_{ij}}{r_s}\right|^2\right].
$$

**Symbols:** $d$ fractional separation including a periodic image, $R_{ij}$ in bohr, $b\in\{0.65,1,1.6,2.5,4,6.5\}$, $L$ in bohr. The whole added $\log|\Psi|$ of the older transferred layer scales as $\sqrt{r_s/50}$.

**Why a square root:** at fixed $R/r_s$ the kinetic energy scales as $r_s^{-2}$ and the Coulomb energy as $r_s^{-1}$, so a local oscillator has frequency $\propto r_s^{-3/2}$ and its Gaussian exponent, at fixed $R/r_s$, grows as $\sqrt{r_s}$. This is a motivation, not a proof.

**Holds when:** tested for square cells, 21 to 74 electrons, $r_s$ from 40 to 75, by reweighting. Later layers reuse $\tau(r_s)$ down to $r_s=1$ without a separate test of the power. The first tests started from checkpoints with the uncapped displacement term, so their energies only describe the region that was sampled (F-095, F-141). Using box units instead of $r_s$ units fails at larger $N$ (F-051).

**In the code:** [the scaled layer](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/state_transfer.py#L13-L27), [the time](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-density/build.py#L11-L27).

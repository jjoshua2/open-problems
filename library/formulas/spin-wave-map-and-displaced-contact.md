---
title: Spin-odd density-wave map, and why it moves the electron contact point
origin: ours
source:
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: slope and position of the unlike-spin contact kink measured on the packaged state of PR 15. The PR text lists only the innermost of the five nested maps and does not mention the shift of the contact. Compression to c = 0.08 on eight configurations stays negative
code: coulomb-backflow-state-26
experiments: V-023, V-024, F-034
added: 2026-12-23, Claude
---

$$
\Psi'(v)=\Psi(y),\qquad v_i=y_i+\frac{\sigma_i}N\sum_{G}\hat G\,f_{|G|}\sum_j\sigma_j\sin G\cdot(y_i-y_j)
$$

**Symbols:** $\sigma=\pm1$ spin, 8 shells with one strength $f$ each. The inverse is found by 24 fixed-point steps.

**What goes wrong at contact:** put an up and a down electron at the same point $v$. Their shifts have opposite signs, so $y_\uparrow\ne y_\downarrow$ and the pair term sees a gap. The kink of $\Psi'$ sits where $y_\uparrow=y_\downarrow$, about 0.5 bohr away from true contact (median 0.47, largest 0.77 over our draws at $r_s=50$). At true contact the slope is 0 and should be 1.

**How much it matters:** little for this entry. 0.5 bohr is 0.01 $r_s$ and unlike electrons rarely come that close at $r_s=50$. The local energy keeps an unbalanced $1/r$ there, which only adds rare spikes to the variance. At $r_s$ below 10 the same map would hurt.

**How to avoid it:** use maps that move two electrons at the same point by the same amount. Charge waves do that. For a spin map, multiply the shift by a factor that goes to zero when an unlike electron comes close. Radial pair maps keep the contact point but still change its slope, see [contact-slope-after-flow](contact-slope-after-flow.md).

**The entry has five nested maps** around a neural state with 1711 numbers: a Coulomb-action map (8 steps), a compact map (3), a Gaussian map (8), a charge-triangle flow (18) and this one. It also carries the *uncapped* displacement term $\tfrac12w\sum_i|F_i|^2$ with $w=+0.0021$ bohr$^{-2}$, the kind that failed the compression test elsewhere (F-095). Here the largest $B$ of our eight draws is $-65$ at $c=0.85$ and falls to $-2310$ at $c=0.08$, so it passes that small rerun.

**In the code:** [state.py of #15](https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8/state.py#L31-L53).

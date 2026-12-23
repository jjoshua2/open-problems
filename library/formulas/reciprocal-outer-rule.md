---
title: Reciprocal rule for the outer amplitude
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: this is an empirical fit, so derived here means the numbers were replayed (report.py in HEG2D-repair passes) and the rule compared with law.py line 7 and response.py line 8.
code: response-polynomials
experiments: E-051, E-056, V-054, V-056, F-060
added: 2026-12-23, Claude
---

$$
A=pP+\frac{Q}{p},\qquad p=1+\frac{r_s}{20},\qquad P=-\tau V_\ell,\quad Q=-\frac{L^2}{2\tau}|D|^2 .
$$

**Symbols:** as in [the time formula](imaginary-time-displacement-amplitude.md). The rule is the same as replacing $\tau$ by $p\tau$ in both terms while keeping the softening width at $4\sqrt\tau$.

**Fitted on:** eight samples of plain Slater-Jastrow-backflow cells (21 polarized and 26 balanced at $r_s=10,20,30$; 37 polarized and 42 balanced at 30). The number 20 was picked to suit those, not derived. Then tested, unchanged, on 37 and 42 electrons at 10 and 20, on 21 at 40, and on states carried over to 30.

**Holds when:** the starting state is a plain Slater-Jastrow-backflow fit in a square cell. It fails on the 26-electron neural state at $r_s=50$, where the spectral shape is better (F-060). The best strength depends on correlations that are already in the starting state.

**In the code:** [the rule](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-repair/law.py#L5-L16).

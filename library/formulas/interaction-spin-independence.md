---
title: Why the motion-amplitude interaction barely moves with polarization
origin: ours
source:
models: HEG2D
status: derived
checked_how: large-v series by sympy and numeric v=5..80; continuum q integral scanned h0=0.05..0.2, rs=10/22/30, zeta=0..1, by Muse, 2026-12-23
code:
experiments: O-31, F-076, F-077
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

$$
I_{\rm mode}\xrightarrow[v\to\infty]{}\frac{F\,(\ell_1-\ell_{1/2})(1+\ell_1\ell_{1/2})}{4\ell_1\ell_{1/2}},\qquad
v(q,\zeta)=\sqrt{S_0(q,\zeta)^{-2}+8r_s/q^3}
$$

**Symbols:** $I=E_{10}+E_{01}-E_{11}-E_{00}$ extra saving when motion and amplitude both double, µHa/e. $v=1/S_{\rm RPA}$ charge oscillator, $q=kr_s$, $\zeta$ polarization, $\ell_d=(1+h/8)^{-16d}$ motion factor, $F$ charge amplitude field from [collective-oscillator-costs](collective-oscillator-costs.md), $S_0$ ideal charge structure factor summed over spins.

**Derivation:** motion and amplitude here are charge-only, so only the charge mode enters. Per mode $E=(Z-v)^2/4Z$, $Z=1+\ell_d(v-1-2aF)$; large-$v$ term $v(1-\ell_d)^2/4\ell_d$ is independent of amplitude fraction $a$ and cancels exactly in $I$. Limit above is $v$-independent, hence $S_0$- and $\zeta$-independent; corrections $O(1/v)$. Coulomb also dominates $v$ (fraction >=0.936 at $r_s=22$, $q\le2$).

**Numeric:** rs22, h0=0.1: I=54.42/54.45/54.60/54.74 at zeta=0/.36/.8/1 (+0.34% at .8), matching archived magnitude 51.7-55.6. rs10 drift to zeta=1 is +1.6%, rs30 +0.4%.

**Holds when:** charge-only motion/amplitude family, rs>=20: predict I(zeta) from I(0) within ~1%. Archived ~7% spread is leakage (spin-dependent nodes/backflow, exchange dependence of h/F, finite shell), not charge physics. Does not apply to M or A separately (F-077).

**In the code:** [spin_interaction.py](https://github.com/jjoshua2/open-problems/blob/752a898e8bb41bc2785a04bd9dfbd34c32953c30/research/o31-spin-interaction/spin_interaction.py), results in same folder at that commit.

**Other problems** (our inference, not tested): 3D charge mode has $12r_s/q^4$ in $v^2$, cancellation should be stronger; spin-dependent motion would break it, a falsifier.

---
title: Separate the core and nodal contributions to an energy discrepancy
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex checked exact sample sums and covariance at 128/31 on Cross, then repeated the partition on both Refit sizes at 31 by 2026-12-27.
code: cross-kinetic-controls
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

Use two independent ensembles for the same real trial $\psi$ and Hamiltonian. The direct mean $D$ samples $|\psi|^2$. The [guided mean](kinetic-guide-distribution.md) $G$ samples $|\psi|^2(1+q/c)$ and divides its weighted sum by the weight sum with $w=(1+q/c)^{-1}$. Here $q=|\nabla\log|\psi||^2$ in coordinates scaled by $r_s$, $c=3N$ for $N$ electrons in the test design. Both population averages integrate the same physical law.

Let $T=-K\Delta\psi/\psi$, $K=10^6/(2Nr_s^2)$, $E=T+V$ for potential $V$, and $B=T-Kq$ the [kinetic residual](local-energy-kinetic-estimators.md), all in µHa/e. Set $s=10c/(10c+q)$ and fix a reference energy $E_*$ near the expected mean. Then

$$
 E_{\rm part}=E_*+D[s(E-E_*)]+G[(1-s)(E-E_*)],
 \qquad B_{\rm part}=D[sB]+G[(1-s)B].
$$

This follows from $s+(1-s)=1$. At a regular simple node at signed distance $d$, $E=O(d^{-1})$, $B=O(d^{-2})$ and both $s,w=O(d^2)$. The direct core and weighted guide tail contributions to energy vanish there. Both terms of the residual stay finite there. The direct residual has divergent second moment at such a node. The guide-to-direct normalization ratio $Z=1+D[T-B]/(Kc)$ also equals the reciprocal of the unweighted guide average of $w$ in the population. A raw direct estimate of $Z$ has the same variance issue as raw B. Their discrepancies give dependent diagnostics. Other singularities, mixing and finite-sample ratio bias still matter.

The exact sample discrepancy $D[E]-G[E]$ splits into a core term $E_{\rm part}-G[E]$ and a tail term $D[E]-E_{\rm part}$. Retain their covariance. The reference affects the allocation of finite-sample fluctuations. This diagnostic does not give a third independent confirmation.

[Implementation](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.py#L123-L173) and [joint covariance](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.py#L189-L222) on `codex/heg-cross-motion`. The [pilot](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/controlFit.json) freezes $E_*=-30956.5$ for 128/31, and calibrates separate zero-mean controls. In the [Cross holdout](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/control.json) with X3–5 and guide 13–14, the partition yielded energy −30956.640 ± .079 and balance +.51 ± 1.83 µHa/e. The pilot direct minus guide energy difference of +.356 ± .129 fell to +.003 ± .149 on those jobs. The design was post-hoc.

Using separate Refit trials at $r_s=31$, partition balance was [−2.64 ± 2.11 at 64](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/refitGuide64r31s21_22x4096.json) and [+3.16 ± 1.74 at 128](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/refitGuide128r31s21_22x4096.json). The latter energy had a first-minus-second-half difference of +.369 ± .153. [Direct mobility checks](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/kinetic-results.md) found sparse visits to the high-gradient region. Finite local second moments alone cannot ensure equilibration.

**Other problems**

Our inference for HEG3D is to reuse the identity with the full three-dimensional score. Choose the scale and reference on separate data and check the tail contribution at the new density.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).

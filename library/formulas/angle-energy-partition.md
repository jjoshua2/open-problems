---
title: A symmetric kinetic estimator for two states whose nodes can differ
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex matched nine guide and shift combinations to direct periodic weak-form integrals at displaced zeros
code: angle-bridge-square
carries_to: HEG3D, Hchain
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Let $a,b$ be real trials for the same continuum Hamiltonian $H=V-K\Delta$, with matching boundary conditions. Fix either relative scale before scoring. Put $R^2=a^2+b^2$, $p=a^2/R^2$, $q=b^2/R^2$, $g_i=\nabla\log|i|$, $E_i=Hi/i$ and $P=Kpq|g_a-g_b|^2$. For HEG in scaled Cartesian coordinates with $N$ electrons, $K=500000/(Nr_s^2)$ in microhartree per electron.

$$
\langle a,Ha\rangle=\int R^2[p(p E_a+q E_b)-(p-q)P],
\qquad
\langle b,Hb\rangle=\int R^2[q(p E_a+q E_b)+(p-q)P].
$$

Use $a/R=\cos\theta$, $b/R=\sin\theta$ locally. Projecting the Schrödinger operator gives $E_R=pE_a+qE_b-P$ and $P=K|\nabla\theta|^2$. Integration by parts on the amplitude gives the two equations. Divide by each state's own norm. The sum of the numerator integrands is unchanged pointwise. The expected energy difference is unchanged. The sample variance can change greatly.

[Proof and limitations](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/angle.md), [estimators](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/angle21.py#L15-L40), [checks](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/toyAngle.json). Shared zeros require care. The angular singularity has finite integral bounded by the original Dirichlet forms. An ordinary squared-amplitude sampler need not give a finite second moment. Try the [gradient guide](kinetic-guide-distribution.md) and monitor tails. Transfer to other real continuum models with the kinetic metric adjusted is our inference.

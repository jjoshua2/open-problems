---
title: Stochastic reconfiguration step
origin: standard
source: sorella-2005
models: tJ, Hubbard, J1J2, HEG2D, HEG3D
status: checked
checked_how: Claude 2026-12-23: on a random real 5-parameter state in 40 dimensions the step equals the least-squares projection of (H-E)psi onto the tangent space, and the force is half the energy gradient (8 digits)
code: tj-agp-vmc, marshall-rbm-j1j2
experiments: V-103, V-104
added: 2026-12-23, Claude
---

$$
\delta\theta=-\tau (S+\epsilon I)^{-1}f,\qquad
S_{ab}=\langle O_aO_b\rangle-\langle O_a\rangle\langle O_b\rangle,\qquad
f_a=\langle O_aE_L\rangle-\langle O_a\rangle\langle E_L\rangle=\tfrac12 \partial_aE
$$

**Symbols:** $O_a=\partial_a\ln\psi$ for real parameters and real $\ln|\psi|$, averages over $|\psi|^2$, $\tau$ the step, $\epsilon$ the shift.

**Watch the factor 2:** the energy gradient is $2f$. Codes that use $2f$ need half the step.

**What our t-J code adds** (fine for training, never for a reported energy): local energies clipped at 10 median deviations, shift $0.02\cdot0.985^n+5\cdot10^{-4}$, step $0.06\cdot0.99^n$ with the length of the update capped at 0.25, and the pairing function rescaled each step.

**In the code:** [t-J training loop](https://github.com/jjoshua2/open-problems/blob/509e2ba6f8de729100dad58f12b4cf7055c1ef42/qmbl-other-families/vmc_tj_stripe.py#L425-L454).

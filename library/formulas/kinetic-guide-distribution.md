---
title: Sampling more near the nodes: the kinetic guide
origin: ours
source: trail-2010
models: HEG2D, HEG3D
status: derived
checked_how: unbiased mean, per-draw variance and its derivative on a 1D toy with nodes tested numerically by Claude, 2026-12-23; the Metropolis ratio was read line by line
code: kinetic-guide-sampler
experiments: E-173, E-171, F-031, V-002
added: 2026-12-23, Claude
---

$$
\pi_c\propto|\psi|^2(c+T_g)=c|\psi|^2+K|\nabla\psi|^2,\qquad T_g=K|\nabla\log|\psi||^2,\qquad \langle A\rangle_{\psi^2}=\frac{\langle A/(c+T_g)\rangle_{\pi_c}}{\langle1/(c+T_g)\rangle_{\pi_c}}
$$

$$
\text{variance per independent draw: }(c+\langle T_g\rangle)\left\langle\frac{(A-\langle A\rangle)^2}{c+T_g}\right\rangle_{\psi^2}
$$

Metropolis exponent and drift factor:

$$
2\log\left|\frac{\psi'}{\psi}\right|+\log\frac{c+T_g'}{c+T_g}+\log\frac{q(x'\to x)}{q(x\to x')},\qquad \text{drift}\times\min\left(1,\frac{c+\mu}{c+T_g}\right)
$$

**Symbols:** $K=5\times10^5/(Nr_s^2)$, energies in µHa per electron, $c>0$ in the same units, $\mu$ the typical $T_g$ from a pilot, $q$ the proposal density with its own drift at each end.

**Why:** at a simple node $|\psi|^2\sim x^2$ and $T_g\sim K/x^2$. The mean of $T_g$ is finite but its square is not integrable, so the usual check "Laplacian kinetic energy equals gradient-squared kinetic energy" has a misleading error bar. Under the guide, the weighted $T_g$ is bounded.

**Precedent:** sampling a distribution other than $|\psi|^2$ is the subject of trail-2010, which was not opened for this entry.

General variance theory: [guided-sampling-variance](guided-sampling-variance.md). Unlike a guide that is a positive factor times $\psi$, this one does not vanish at the nodes, so it also gives finite variance to node-moving gradients.

**Holds when:** $T_g$ is cheap, which it is when the sampler already uses gradients. Start with $c=0.2\mu$ and take $\mu$ from the same state: a wrong $\mu$ cut the acceptance in half (E-171). It does not make the energy itself more precise. The best $c$ depends on the observable and is nearly flat for the energy. Weight efficiency was above 97 percent, which says nothing about correlation along the chain.

**In the code:** [spinfit/guide.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinfit/guide.py#L3-L40), general version for 2D and 3D [lowq/guide_transfer.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/guide_transfer.py#L7-L47).

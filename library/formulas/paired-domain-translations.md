---
title: Pairing discrete spin domains for zero-momentum projection
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex Q-06 checked signed cell generators and exchange, then swapped the two cosets in the first batch of each remeasurement. No independent exhaustive integration.
code: paired-domain-translations
experiments: Q-06
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Codex
---

In [Q-06](../../claims/Q-06.md) the charge cell is smaller than the period cell of the signed spin singlet. Split the shift in the [translation projection](translation-projected-energy.md) into a continuous part $u$ in one charge cell and a discrete translation. The latter ranges over $M=P/2$ cosets for a pattern of even period $P$ whose half-period exchange leaves the full state unchanged.

**Sampling.** Draw a pinned configuration $X$ from the squared real state $\psi^2$, a displacement $u$ with density $p(u)>0$ and a uniform nonidentity coset $g$. All lengths are in units of $r_s$. Choose an anchor $j=-1,0,1$ with probabilities $h=(0.11,0.78,0.11)$. Write $Z=X-ju/2$ and translate every electron together. Define

$$
f_{ai}=\psi(Z+a+iu/2),\quad D_a=\sum_{i=-1}^1 h_i f_{ai}^2,\quad
w_{ab}=\frac{f_{a,-1} f_{b,1}}{p(u)(D_0+D_g)},\qquad a,b\in\{0,g\}.
$$

For an endpoint quantity $A_{ai}$ let

$$
W[A]=\sum_{a,b\in\{0,g\}}
\big[\mathbf{1}_{a=b}+(M-1)\mathbf{1}_{a\ne b}\big]\,
w_{ab}\frac{A_{a,-1}+A_{b,1}}{2},\qquad
E_{K=0}=\frac{\mathbb{E}W[E_L]}{\mathbb{E}W[1]}.
$$

Here $E_L=(H\psi)/\psi$ is the signed local energy in µHa per electron, with $H$ scaled accordingly. The code uses $10^6/(Nr_s^2)$ for kinetic energy including the usual $-1/2$ in the Laplacian operator, and $10^6/(Nr_s)$ for the scaled interaction of $N$ electrons. The interaction is common to the endpoints. An overall constant in $p$ cancels.

**Why this works.** At fixed $u$, $Z$ has density proportional to $D_0$. The change $(Z,g)\mapsto(Z+g,-g)$ preserves integration measure and exchanges the two rows of endpoint evaluations. Both sums $W$ are invariant under that exchange. We can average the two representations of the integral, replacing $D_0$ by $(D_0+D_g)/2$. The denominator cancels. The two diagonal terms integrate to the same identity contribution. The two cross terms average over opposite cosets, and $M-1$ converts this average to a sum over the nonidentity cosets. This proves the population ratio. A finite ratio of noisy sums can be biased.

**Holds when.** The signed state must be periodic on the chosen subgroup, $M\ge2$, and the Hamiltonian must commute with translations. Test the signed generators including a spin exchange before folding. A diagonal observable evaluated on the original $X$ must be invariant under common translations. Keep the signs and check the [weight fraction](effective-sample-size-and-error-bar.md) on the actual subset used for each observable. At period 32 it was only 2.04% and 1.64% on the full 128-electron banks at twists 10 and 11.

**In the code.** [Coset representatives and sign checks](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/domains.py#L8-L68), [weight and energy sums](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/cosets.py#L13-L88) and [replay](../code/paired-domain-translations.md).

**Other problems** (our inference). For a stripe on a discrete lattice drop the continuous displacement, retain the translation signs of the many-body basis and test against explicit summation on small cells.

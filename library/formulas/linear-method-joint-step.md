---
title: Linear method, and our joint step for orbitals and amplitude
origin: paper
source: toulouse-2007, sorella-2005
models: HEG2D, HEG3D
status: checked
checked_how: 2026-12-23 Claude. Compared Toulouse-Umrigar Eqs. 28, 53, 54 with joint/coupled.py; matrix elements, eigenvalue form and block elimination agree with exact sums in a 40-state toy problem to 1e-14. Two deliberate differences are listed below.
code:
experiments: E-152, E-153, E-150, E-151, F-139
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

Use tangent states made orthogonal to the current state, $\bar\psi_i=\psi_i-\langle O_i\rangle\psi$ with $O_i=\psi_i/\psi$ and $\psi_i=\partial_i\psi$. With averages over $\psi^2$,

$$
S_{ij}=\langle\delta O_i\,\delta O_j\rangle,\qquad
b_i=\langle\delta O_i\,(E_L-E)\rangle,\qquad
M_{ij}=\left\langle\delta O_i\,\frac{(H-E)\bar\psi_j}{\psi}\right\rangle .
$$

The linear method is the lowest solution of

$$
(M-\delta\,S)\,p=-b,\qquad \delta=b^Tp ,
$$

which is the generalized eigenvalue problem $\bar H p=E_{lin}\bar S p$ with $E_{lin}=E+\delta$ and the first component set to 1. Our joint step drops the shift ($\delta S=0$), adds a diagonal ridge and eliminates the amplitude block. Split M into orbital block $M$, amplitude block $G$ and cross block $C$, with gradients $b_n$ and $b_a$:

$$
t=-(M-CG^{-1}C^T)^{-1}(b_n-CG^{-1}b_a),\qquad a=-G^{-1}(b_a+C^Tt).
$$

**Symbols:** $E_L=H\psi/\psi$, $E=\langle E_L\rangle$, $\delta O=O-\langle O\rangle$. $b$ is **half** the energy gradient. $S$ is the overlap matrix, not the kinetic metric. p is the change of the parameters before any rescaling.

**Rescaling for nonlinear parameters** (Toulouse-Umrigar Eqs. 32 to 34): divide the step by $1-\sum_iN_ip_i$, where

$$
N_i=-\frac{(1-\xi)\sum_jp_jS_{ij}}{(1-\xi)+\xi\sqrt{1+\sum_{jk}p_jp_kS_{jk}}} .
$$

$\xi=1$ leaves the step alone, $\xi=0$ is the most cautious and $\xi=1/2$ is their choice. We do not use this. We shorten the whole step until its norm in S is below a cap.

**Holds when:** the change of state is small. Dropping $\delta S$ is only safe when M is positive. In the toy problem M had a negative eigenvalue: the step without the shift **raised** the energy by 0.74 while the full linear method lowered it by 3.57. That is why the code adds a ridge.

**In the code:** [coupled.py lines 3 to 56](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/coupled.py#L3-L56). The amplitude block uses integration by parts, $G=\tfrac12\langle\nabla F\cdot\nabla F\rangle+\langle FF(E_L-E)\rangle$ in Hartree units.

**Differs from the paper:**
- [Line 17](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/coupled.py#L17) replaces the orbital block by $(M+M^T)/2$. The paper advises against this in Sec. IV B. Both are right on average, but the plain estimator has no noise at all when the tangent space contains an exact state. In a test (harmonic oscillator, 400 samples, exact state in the span) the scatter of the answer was $10^{-16}$ for the plain matrix with the eigenvalue solve, $1.8\times10^{-3}$ after symmetrizing, and $2.5\times10^{-3}$ for our step without the shift.
- The gradient uses the column $\langle\delta O_iE_L\rangle$ only. The paper keeps a separate row estimator with $\langle\partial_jE_L\rangle$, which helps the same cancellation.

These cost precision, not correctness. They are worth trying before more damping, because E-152 lost energy on fresh chains where the forecast was a clear gain.

**Watch out for:** for parameters that move the nodes, $\delta O$ and $E_L$ both grow like one over the distance to the node. Their product under $\psi^2$ sampling has tails like $x^{-5/2}$ and **no finite variance**. See [guided-sampling-variance](guided-sampling-variance.md).

**Other problems** (our inference, not tested): the same matrices exist for any trial state with cheap log derivatives.

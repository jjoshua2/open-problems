---
title: Separate powers of hopping and exchange on a trial state (contains two Lanczos steps)
origin: ours
source: sorella-2001
models: tJ
status: derived
checked_how: Claude 2026-12-23: the six basis functions of the submitted code equal a brute-force two-step enumeration (6513 and 6050 paths) on two random 8x8 configurations to all printed digits. The fitted weights were not refitted
code: tj-krylov-basis-state
experiments: E-134, F-134
carries_to: Hubbard, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

$$
\psi=\left[c_0+c_1T+c_2W+c_3T^2+c_4(TW+WT)+c_5W^2\right]\psi_0,\qquad H=T+W
$$

$$
\mathcal H c=E \mathcal S c,\qquad \mathcal S_{ab}=\langle\phi_a\phi_b\rangle_{\psi_0^2},\quad \mathcal H_{ab}=\langle\phi_a (H\phi_b\psi_0)/\psi_0\rangle_{\psi_0^2},\quad \phi_a=\frac{(O_a\psi_0)(x)}{\psi_0(x)}
$$

**Symbols:** $T$ hopping, $W$ the exchange with its diagonal part $J\sum(S^zS^z-nn/4)$, $\psi_0$ the pairing state. $c$ only matters up to a factor.

**Why:** two Lanczos steps are the special case $c_1=c_2$, $c_3=c_4=c_5$. The larger span can only lower the energy at the exact minimum. Hopping and exchange need different weights, so splitting them costs nothing extra: the same two-step paths are visited.

**Holds when:** the weights are fitted on one sample and the energy measured on another. Otherwise the energy is biased low. The state is a normal wavefunction, so its energy is an upper bound.

**Cost:** about 6000 determinant ratios per amplitude on 8x8, and a local energy needs about 80 amplitudes. That is why no full verifier run exists yet.

**Watch out for:** a list of active bonds must hold all 128. A limit of 96 once biased the readout by 0.011 per site (F-134).

**In the code:** [basis functions](https://github.com/jjoshua2/open-problems/blob/09732d60792116713ba4cded99a28e094fc68d07/research/tj-basis/submission-basis/state.py#L356-L371).

**Other problems** (our inference, not tested): split the Hamiltonian into its natural parts: hopping and double occupancy, or J1 and J2 bonds.

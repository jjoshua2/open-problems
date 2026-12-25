---
title: Sums over the Hamiltonian that average to zero for every state
origin: standard
source: assaraf-1999
models: J1J2, Heisenberg, tJ, Hubbard, TFIsing, HEG2D, HEG3D, Hchain
status: checked
checked_how: mean zero to 1e-13 by full enumeration on J1-J2 4x4 and 4x3, Hubbard 3x3 and 4x2; mean zero within errors on samples of three submitted states; Devin, 2026-12-25
code: zero-mean-sampler-check
experiments: E-173, E-236
added: 2026-12-25, Devin
---

$$
C_g(x)=\sum_{y}H_{xy}\frac{\psi(y)}{\psi(x)}\,[g(y)-g(x)],\qquad \langle C_g\rangle_{\psi^2}=0
\qquad\text{and in the continuum}\qquad C_g=-\tfrac12\left(\nabla^2g+2\,\nabla\ln|\psi|\cdot\nabla g\right)
$$

If the samples follow $\psi^2(1+h)$ instead, with $\langle h\rangle=0$:

$$
\delta E=\langle h\,E_L\rangle,\qquad \langle C_g\rangle=\langle h\,C_g\rangle=-\tfrac12\sum_{xy}\psi(x)H_{xy}\psi(y)\,[h(y)-h(x)][g(y)-g(x)]
$$

**Symbols:** $\psi$ and $H$ real, $g$ any function of the configuration. For complex states take the real part. On a lattice the sum needs no new amplitude: the energy already uses every ratio.

**Three things follow:**

- **The energy of a trained state hides sampler errors.** When the energy is stationary in a parameter that multiplies $g$, $\langle g\,(E_L-E)\rangle=0$. So $\delta E=0$ for $h\propto g-\langle g\rangle$, while $\langle C_g\rangle$ is not zero. Two samplers that agree in energy have not been tested in those directions.
- **$g=\ln|\psi|$ in the continuum gives $T_L-T_G$,** the difference of the two kinetic energies the verifier already compares. The lattice version is the same test, and the lattice route had none.
- **A smooth $g$ is the better test for electrons.** $T_L-T_G$ has a heavy tail at the zeros of $\psi$. With $g=|\rho_k|^2$ the tail is mild, and only the gradient of $\ln|\psi|$ is needed, no Laplacian.

**Holds when:** every pair $x,y$ joined by $H$ is included, $\psi$ has no kinks, and $g$ is smooth and periodic in the cell.

**It cannot see:** a local energy with a wrong constant factor, or a region no chain visits whose edge has little weight.

**Names elsewhere:** zero-variance estimators (Assaraf and Caffarel), Stein's method for testing samples (Gorham and Mackey, 2015).

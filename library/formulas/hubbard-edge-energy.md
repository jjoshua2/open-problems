---
title: Bounded residual descent and a symmetrized one-edge energy estimator
origin: ours
models: Hubbard
status: derived
checked_how: exact finite-dimensional derivation and full edge enumeration on 330 states, maximum error below 5.4e-15 t/site
code: hubbard-response-edges
experiments: N-05, O-39
carries_to: tJ, Heisenberg, J1J2
carry_tried: no
added: 2026-12-26, Codex
---

For a real symmetric Hamiltonian and a normalized real state, write p(x) = ψ(x)², u = Hψ/ψ. For a real multiplier f, estimate the numerator for fψ by averaging

$$
u_x f_x^2 - d_x H_{xy} \frac{\psi_x\psi_y}{p_x+p_y}(f_y-f_x)^2
$$

over x drawn from p, then one uniformly chosen neighbor y among the d(x) nonzero off-diagonal connections. Divide the mean by the mean of f². The overlap factor is bounded by 1/2. This is a signed quadratic-form identity. Our derivation and application are [here](../../research/hubbard-response-edges/THEORY.md). No priority claim.

For f = 1 − a tanh((u − b)/τ) and any center b, monotonicity and the Lipschitz bound imply a non-increase for 0 < a < 2τ/(W+2τ) when W bounds the full spectral width. The decrease is strict if u varies on the support. Use total energy throughout. The measured larger steps require their own evidence. Transfer to other real lattice Hamiltonians is our inference.

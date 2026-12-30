---
title: Krylov spans, canonical exponentials, propagator backflow and local-energy factors are four parametrizations of one correction object
state: works
models: Hubbard, tJ, HEG2D, HEG3D
formulas: hopping-exchange-krylov-basis, propagator-backflow, imaginary-time-displacement-amplitude, nearest-neighbour-backflow-hubbard
code: 
experiments: E-321, E-344, E-345, Q-11, E-134, N-04
carries_to: J1J2, Heisenberg
carry_tried: partly
added: 2026-12-24, Devin
---

**The idea:** every successful correction to a mean-field or determinant reference state, across the lattice and continuum work in this repository, is a truncation or parametrization of the same object: a short imaginary-time propagation (equivalently a canonical rotation) of the reference. They differ only in which factor of the split propagation they keep and how the configuration dependence is represented:

1. **Linear operator-Krylov spans** `[c0 + c1 T + c2 W + ...] psi` (hopping-exchange-krylov-basis, the Lanczos step `psi (1 + alpha E_loc)`): exact small-order algebra, no resummation, cost grows with order.
2. **Operator exponentials** `exp(eta S) psi` with `S` the interaction-dressed hopping generator: the Schrieffer-Wolff canonical rotation of the Hubbard model, whose orbital commutator is exactly configuration-dependent backflow (tracker physics.md sections 14-20). Beats its own linear truncation in all nine ED cases tested there.
3. **Propagator backflow** `<x| e^{-tK/2} e^{-V[x]} e^{-tK/2} |Phi0>`: because the middle factor is a *one-body* diagonal operator whose coefficients are read off the target configuration, the whole product stays one-body and each amplitude is one determinant. This is the practical exact-resummation form of (2): the orbitals are propagated through the doublon-counting field.
4. **Diagonal multiplicative factors** `psi exp(-t a u) (1 - t(1-a) u)` with `u = E_loc - m` (the switched-exponential local-energy factor): captures only the part of the propagation diagonal in configuration space.

**Where it stands:** exact diagonalization on Hubbard 2x4_P (2,2) at U = 8 (X-exp-fermion-scaling, marginal-gain decomposition in full Fock space): adding the switched-exponential-factor state to the optimal Krylov-2 span lowers the energy by **0.004 mHa/site** — the factor's direction is already inside the linear algebra. Adding the propagator-backflow direction on top of that span still gains **0.18 mHa/site**, with neighbor fields and proper optimization not yet included. The same decomposition at 2x6 and 2x8 is running. Independent confirmation of the ordering: Q-11 found the gain in the orbitals, with amplitude factors at 1.5% or less of held-out variance against 8-11% for the orbital terms; N-04's gain is a two-body response inside the determinant.

**The spin-fermion divide is now measured, not inferred** (X-spin-factor-ed): on nodeless spin systems the local energy linearly explains 81-88% of the exact correction direction's variance at every size tested, and the factor's marginals over the Krylov-2 span are 5-100 times the fermion values; on fermions 23% of the reference weight needs sign flips no positive diagonal factor can represent, and the local energy explains 4%. These observations motivated a sign-quality hypothesis, tested below.

**The reference-quality control experiment** (same branch, fermion_shape_goodref.py): on the same Hubbard ladders, replacing the crude Slater reference by the exact U = 2 ground state (a good-noded reference for the U = 8 problem, sign-flip weight collapsing from 23% to 0.5%) turns every fermion number into the spin numbers: corr u-logR goes from -0.20 to -0.84/-0.96, the explained variance of the correction direction from 4% to 71-92%, and the factor's marginal over Krylov-2 from 0.004 to 0.69-1.53 mHa/site, growing with size. This changes both signs and amplitudes. Sign-flip weight and the correlation of the local energy with the log ratio are possible diagnostics.

**Mechanism proposed by Devin.** The diagonal exponential approximates imaginary time by replacing the Hamiltonian with the local energy on the reference. Near a zero of the reference that proxy can grow as the inverse amplitude. It may then give large weight to a configuration where the desired change was mostly a sign change. The good correlation on spin systems supports an approximate exponential relationship. Near-exact nodes are one possible explanation for the electron-gas observations in X-dress-3d-14 and X-missing-amplitude-26-rs30.

**Not tried yet:** whether the factor's marginal survives on spins when the reference is a good parton state rather than an Ising-like XXZ state (the triangular points, closer to that regime, show smaller but growing marginals). On CPUs the ordering for fermions stands: orbital channels first, Lanczos-type spans where the kernel affords them, diagonal exponential factors only when the first two are paid for.

**Other problems** (our inference, not tested): the continuum cousin is already written down: imaginary-time-displacement-amplitude derives both the backflow displacement and the amplitude cost from one imaginary time, and the HEG amplitude terms that work best (projected three-electron field) are the density-channel pieces of the same object. On the spin systems of the lattice energy-factor thread there are no nodes, so the diagonal factor faces no divergence and may be genuinely larger there — the fermionic nodal structure is what pushes the physics into the orbitals.


## Changes

2026-12-26, Codex. The E-345 comparison cannot identify a purely nodal cause. For an exact U = 2 parent the U = 8 local energy is identically $E_2+6D$ on its support. A positive Gutzwiller reweighting kept the signs and zeros and reduced the switched factor's marginal gain on 75 of 84 held-out cases. The amplitudes and sampling weights both changed. A correlation near −0.9 also allows a nonzero residual. Treat the exponential as an approximation. See the [intervention and data](../../research/hubbard-shell-sectors/README.md) for the test and limits. The old electron-gas interpretation remains a hypothesis.

2026-12-30 UTC, Codex. [Normalized cubic Lanczos amplitudes](../../log/2026-12-30-X-krylov-normalized-cubics-Codex.md) use the parent and its first two orthogonal Krylov corrections without dividing by the parent. Six small transfer cases beat K2 plus the switched factor, closing a median 34.94% of its residual error. A comparable diagonal basis split 3–3 and K3 won four. Combining diagonal and cubic terms helped both frustrated squares against a diagonal plus switch bank control. Try a trained square at matched wall time. [Code and raw comparisons](https://github.com/jjoshua2/open-problems/tree/82e6e4805b71620017cb285928592673acae9265/research/krylov-normalized-cubics).

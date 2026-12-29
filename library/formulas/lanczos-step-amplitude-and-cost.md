---
title: Lanczos step amplitude is the host amplitude times one plus alpha times the local energy, and its cost
origin: standard
source: sorella-2001
models: Hubbard
status: derived
checked_how: Muse 2026-12-23, O-39: exact Hilbert-space Ritz on 3x3 (4+4) and 4x3 (5+5) Hubbard U=8 with AGP/Slater-Jastrow hosts; AGP det sign checked against explicit pair-creator action, H action against explicit full-Fock construction
code:
experiments: O-39
carries_to: tJ, J1J2
carry_tried: partly
added: 2026-12-23, Muse
---

$$
\Psi_1(x) = \big((1+\alpha H)\Psi_0\big)(x) = \Psi_0(x)\,\big(1+\alpha E_L(x)\big),
\qquad E_L(x)=\frac{(H\Psi_0)(x)}{\Psi_0(x)}
$$

**Symbols:** $x$ a configuration in a fixed particle-number/spin sector, $\Psi_0$ the host amplitude (here AGP pairing determinant times Gutzwiller/Jastrow, or Slater-Jastrow), $H$ the Hubbard Hamiltonian in the convention of [hubbard-hamiltonian-convention](hubbard-hamiltonian-convention.md), $\alpha$ a real step size (optimal $\alpha$ from the 2x2 Ritz problem in span$\{\Psi_0,H\Psi_0\}$; two steps use span$\{\Psi_0,H\Psi_0,H^2\Psi_0\}$, split steps span$\{\Psi_0,T\Psi_0,V\Psi_0\}$ with $H=T+V$).

**Holds when:** always, as an identity, wherever $\Psi_0(x)\ne0$. The step cannot leave the symmetry sector of $\Psi_0$ (see [lanczos-steps-on-lattice-states](../ideas/lanczos-steps-on-lattice-states.md)), so the host must already carry the right signs/sector; F-133 is the sign-free failure.

**Measured (O-39, exact, U=8):** 4x3, 5+5, exact -0.897115/site. Slater-Jastrow host -0.855504 (gap 0.041611): one step -0.884417 (closes 69.5% of the gap), two steps -0.890455 (84.0%), split T/V -0.885590 (72.3%). Free-F AGP host -0.854715 (gap 0.042400): one step -0.891199 (86.0%), two steps -0.894466 (93.8%). 3x3, 4+4, exact -0.809368: AGP host -0.769368, one step closes 87.9%, two steps 97.3%. Hosts were optimized by exact expectation; these closures are for hosts with ~0.04/site gaps on tiny clusters and will shrink for better hosts and larger cells (our inference).

**Cost:** one Lanczos amplitude needs one host local energy. With cached determinant inverse, all connected hop ratios cost $O(n_{conn} m)$ flops by rank-1 updates ($m$ electrons per spin, $n_{conn}$ connected configurations, $n_{conn}\approx2.15N$ at 8x48 filling in a synthetic test, N=36..400). Per-sample scoring is a small multiple of a host local-energy evaluation, not $O(N)$ times; an MCMC move needs $E_L$ at the proposed configuration, roughly $n_{conn}/m\approx4.3$ times the host accept-update cost. Training host parameters through the factor $1+\alpha E_L$ is the expensive part (derivatives of $E_L$); freezing the host and training only $\alpha$ / split weights by Ritz on sampled moments avoids it.

**In the code:** branch `o39-lanczos-agp-hubbard-muse` at `efb69c613f995d2f6f4864e8a3852361609941ac`, `research/o39-lanczos-agp/agp_lanczos.py` (exact clusters) and `cost.py` (cost scaling).

**Other problems** (our inference, not tested): same identity on t-J (split version already works there) and J1-J2; in the continuum $H\Psi_0$ diverges at contacts/nodes, so a bounded step is needed instead.

## Retaining an update in the projected space

With the parent, current residual and previous vector in a whitened basis, project out the current state and residual from the old vector, drop a dependent direction and solve the resulting small Ritz problem. Keep the reset control on the same draws. Normalize before interpolating signed amplitudes. Compare with a global polynomial refit to separate the benefit of new basis functions from that of the solver.

[Two frustrated magnets and two Hubbard cells](../../research/retained-direction-large/README.md) show why this matters. On pyrochlore 64, retention added 44 ± 3 millionths/site at step two and 3.0 ± 0.3 at step six in paired half-step sampling. A global quadratic refit alone recovered 221 ± 8 of the 277 ± 9 millionths/site gain. Estimated total energy variance increased from 0.201 to 0.258 while energy improved. The production pair passed with the first error bar flagged. Preserve that warning. Both shuriken attempts timed out. Neither Hubbard state showed a decisive advantage from retention itself.

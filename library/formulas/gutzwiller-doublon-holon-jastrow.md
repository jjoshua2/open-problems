---
title: Gutzwiller, charge and spin Jastrow, and doublon-holon factors for Hubbard
origin: standard
source: 
models: Hubbard
status: checked
checked_how: Claude 2026-12-23: the hop changes used by our kernel give the same local energy as full evaluation of 730 and 760 neighbouring configurations on 8x48 (relative 3e-11 and 5e-9)
code: hubbard-stripe-host-state
experiments: E-130, V-102, E-132
added: 2026-12-23, Claude
---

$$
J=g\sum_i d_i+\tfrac12\sum_{ij}V^c_{ij}n_in_j+\tfrac12\sum_{ij}V^s_{ij}m_im_j+g_1\sum_{\langle ij\rangle}(d_ih_j+h_id_j)+g_2\sum_{\langle\langle ij\rangle\rangle}(d_ih_j+h_id_j)
$$

$$
\psi=\det M_\downarrow[occ_\downarrow]\ \det M_\uparrow[occ_\uparrow]\ e^{J}
$$

Change when an electron of spin $s=\pm1$ hops from $i$ to $j$, with $W^c=V^cn$ and $W^s=V^sm$ taken before the hop:

$$
\Delta J_c=W^c_j-W^c_i+\tfrac12(V^c_{ii}+V^c_{jj})-V^c_{ij},\qquad
\Delta J_s=s (W^s_j-W^s_i)+\tfrac12(V^s_{ii}+V^s_{jj})-V^s_{ij}
$$

**Symbols:** $n=n_\uparrow+n_\downarrow$, $m=n_\uparrow-n_\downarrow$ (not $S^z$, which is half of it), $d=n_\uparrow n_\downarrow$, $h=(1-n_\uparrow)(1-n_\downarrow)$. $J$ is added to $\ln|\psi|$, not to $\ln|\psi|^2$. Sums over $i,j$ run over ordered pairs with the diagonal, hence 1/2.

**Sign of g:** here a negative $g$ suppresses double occupancy (our state has $g=-0.89$). In the constant state of [#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85) the factor is written $e^{-g\sum d_i}$ with $g=+2$. Don't carry a value from one to the other.

**Redundant directions:** at fixed particle numbers a constant added to $V^c$ or $V^s$ changes nothing, and the on-site elements of $V^c$ and $V^s$ only shift $g$. Fix them (ours are 0) or the optimiser drifts.

**In the code:** [full](https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py#L122-L149), [hop change](https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py#L219-L238), [doublon-holon change](https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py#L91-L119).

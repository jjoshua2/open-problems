---
title: Spin-scalar pair operator: singlet/triplet channel Jastrow at exact total spin
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Exact spin-space test N=6 (dim 20), <S^2> <= 8.3e-31 with operator vs 0.039 for Sz Jastrow, cusp slopes 1.00000/0.33333, direct VMC arms; Muse, 2026-12-23 (O-02)
code:
experiments: O-02, F-068, F-034
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
O_{ij} = e^{u_s(r_{ij})P_s + u_t(r_{ij})P_t} = e^{a(r_{ij}) + b(r_{ij})\,\mathbf S_i\cdot\mathbf S_j},\quad
a=\tfrac{u_s+3u_t}{4},\ b=u_t-u_s,\ P_s=\tfrac14-\mathbf S_i\cdot\mathbf S_j,\ P_t=\tfrac34+\mathbf S_i\cdot\mathbf S_j
$$

**Symbols:** $u_s, u_t$ are the pair log-amplitude factors in the singlet and triplet channels at separation $r_{ij}$ (physical units); $\mathbf S_i$ is the spin-1/2 operator of electron $i$ ($\hbar=1$). Exact cusp slopes: $u_s'(0)=1/(d-1)$, $u_t'(0)=1/(d+1)$ in $d$ dimensions (scaled coordinates: multiply by $r_s$). A bulk term added to either channel must have zero slope at contact to keep the cusp.

**Holds when:** each $O_{ij}$ is a spin-rotation scalar, so any ordered product over pairs, and $\exp(\sum_{ij}[a_{ij}+b_{ij}\mathbf S_i\cdot\mathbf S_j])$, maps an exact singlet to an exact singlet; purity is structural. In the $S_z$ basis a parallel pair gets $e^{u_t}$ and an antiparallel pair mixes with its spin-swapped partner via $e^{a-b/4}[[\cosh(b/2),\sinh(b/2)],[\sinh(b/2),\cosh(b/2)]]$, so it is not a multiplicative factor at large $N$ (needs stochastic permutation sampling or a matching restriction). Overlapping pair factors do not commute ($[\mathbf S_i\cdot\mathbf S_j,\mathbf S_i\cdot\mathbf S_k]=i\mathbf S_i\cdot(\mathbf S_j\times\mathbf S_k)$): ordering is a variational choice, channel gains do not multiply pair by pair, and independent-pair screening overcounts. The common scalar Jastrow is the $b=0$ case and cannot satisfy both cusp slopes; the $S_z$ Jastrow is the Ising truncation and contaminates total spin extensively in $N$.

**In the code:** `research/o02-spin-scalar/spin_scalar.py` on branch `o02-spin-scalar-muse` at `37a30a780c527574a49279be905ac384843276db`. Toy test (N=6 trap, not HEG): channel operator beat matched common Jastrow by 0.0555 ± 0.0095 Ha total, most already at common bulk with exact cusp split; extra bulk split $\beta_s-\beta_t=-0.2$ small and unresolved direct. F-068 (HEG contact repair negligible) still stands; HEG value untested.

**Other problems** (our inference, not tested): on Hubbard/tJ the same operator is a spin-rotation-invariant Jastrow distinguishing singlet/triplet bonds; the cusp part is replaced by on-site/near-neighbour channel weights, and the $S_z$-basis pair flips are exactly the spin-exchange moves those samplers already propose.

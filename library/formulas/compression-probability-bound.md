---
title: Bound on how often a compressible configuration can occur
origin: ours
source: 
models: HEG2D, HEG3D
status: derived
checked_how: Claude, 2026-12-23: re-derived by a change of variables. Compared with witness.py lines 48 to 57. bounds.py passes on the stored values.
code: compression-screen
experiments: F-141, F-095, E-049, E-098, V-107
added: 2026-12-23, Claude
---

$$
B_c(x)=2\left[\log|\Psi(T_cx)|-\log|\Psi(x)|\right]+dN\log c,\qquad T_cx=\tfrac12+c\,(x-\tfrac12),\quad 0<c<1,
$$

$$
\Pr_{x\sim|\Psi|^2}\left(B_c(x)\ge b\right)\le e^{-b}.
$$

**Symbols:** $d$ space dimension, $N$ electrons, $x$ in the unit box. For a scan over $K$ fixed values of $c$ the bound is $Ke^{-b}$.

**Why:** where $B_c\ge b$, the density at $x$ is at most $e^{-b}$ times the density at the squeezed point times the volume factor $c^{dN}$. Integrate and change variables. It holds for any one-to-one map if $dN\log c$ is replaced by the log Jacobian.

**What it tells you:** if your chains keep producing draws with $B_c$ in the hundreds, the chains are not sampling $|\Psi|^2$, and their energy is not a variational bound for this state. It needs no energy and no normalization.

**What it doesn't tell you:** a negative scan proves nothing about other shapes or slow modes. The bound is about draws from $|\Psi|^2$. Uniformly random probes may be positive now and then, even for free electrons at mild $c$ (E-098), so positivity on random probes is a warning, not a proof of failure.

**In the code:** [the scan](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/witness.py#L46-L58).

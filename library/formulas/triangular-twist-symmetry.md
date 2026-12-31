---
title: Relating boundary twists by a triangular cell symmetry
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-31. Enumerated the point group exactly, counted translated occupied pairs independently, and compared signed fitted states on 24 positions per phase at 64 electrons.
code: crystal-twist-comparison
experiments: Q-06
experiment_log: X-heg-twist33
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-31, Codex
---

Take triangular primitive vectors in rows of $B$ at nearest-neighbour distance one in lattice units. The finite cell has rows $L=MB$ with integral M. A lattice symmetry R acts on row coordinates on the right. Find S from $BR=SB$. Its action on cell rows is $U=MSM^{-1}$. The symmetry preserves this torus if U is integral and unimodular. For phases $(-1)^{q_j}$ on translating one electron through cell vector j, the twist of $\psi_q(XR)$ is $Uq\bmod 2$. To map two boundary conditions compare this column vector with the requested source twist. A twist match alone does not prove that a selected open shell or approximate wavefunction is covariant.

At $M=8I$, $S=((0,1),(-1,1))$ gives the 60 degree rotation, so $U(1,1)^T=(1,0)^T$. At $M=((12,-8),(-2,12))$ only identity and inversion preserve the cell among the 12 triangular point operations. Neither interchanges 10 and 11. Check the occupied shell and the full signed amplitude. If a projected trial integrates over translations, rotate the shift as well. A constant sign cancels in the endpoint product.

On either torus, for N fully polarized electrons, area $A=\pi N$ in scaled units and $k$ the momenta in reciprocal scaled units, the free determinant twist difference is the difference of

$$ {10^6\over 2Nr_s^2}\sum_i |k_i|^2 -
{10^6\pi\over N A r_s}\sum_{i\ne j}|k_i-k_j|^{-1}. $$

The second sum runs over ordered occupied pairs and follows from $2\pi/|q|$ exchange. The direct term cancels with the background and the self term is common to both twists. Units are µHa/e. This is a trial-state diagnostic at the interacting Hamiltonian. It need not predict the sign after optimization.

[Integer test](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist33.py#L28) · [Occupied-pair and full-state checks](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist33.py#L49) · [Observations](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist.md). In 3D enumerate the appropriate point group and change the Coulomb kernel. On lattice Hamiltonians the transformation must also preserve the couplings and internal basis.

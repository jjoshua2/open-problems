---
title: J1-J2 and Heisenberg models in Pauli units, and the factor 4N
origin: standard
source: 
models: J1J2, Heisenberg
status: checked
checked_how: Claude 2026-12-23: reran our exact diagonalisation on 4x4 at J2 0.5 (-0.5286202094621779 per site, equal to the QMBL row) and the 16-site ring
code: verifier-lattice-scorer, ed-spin-lanczos, marshall-rbm-j1j2
experiments: E-135, E-139, V-104
added: 2026-12-23, Claude
---

$$
H=J_1\sum_{\langle ij\rangle}\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j+J_2\sum_{\langle\langle ij\rangle\rangle}\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j,\qquad
\boldsymbol\sigma=2\mathbf S
$$

$$
\left(\frac{E}{N}\right)_{\mathbf S\cdot\mathbf S}=\frac{E_{Pauli}}{4N}
$$

**Symbols:** $J_1=1$. QMBL stores the total $E_{Pauli}$. Papers and our tables quote $\mathbf S\cdot\mathbf S$ per site. Each bond once: $2N$ nearest and $2N$ diagonal bonds on a periodic $L\times L$ lattice with $L\geq3$.

**Watch out for:**

- The transverse-field Ising rows are also in Pauli units, but per site there means $E/N$, without the 4.
- The verifier applies no sign rule. The Marshall sign $(-1)^{N_\uparrow(A)}$ must be part of the state.
- If a code works with $\mathbf S$ operators, multiply its total by 4 before you store it in an MPS file.

**Reference:** 6x6 at $J_2=0.35$: $E_{Pauli}=-78.54980781$, or $-0.54548478$ per site.

**In the code:** [conventions](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py#L1-L36), [divisor](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/instance.py#L37-L52).

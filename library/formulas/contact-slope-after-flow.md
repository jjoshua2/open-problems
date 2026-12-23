---
title: Error of the electron contact slope caused by backflow and a coordinate map
origin: ours
source: 
models: HEG2D
status: derived
checked_how: cofactor formula re-derived and tested on a 3-electron toy determinant with a linear backflow term: agrees to 1e-5, by Claude, 2026-12-23. Chain rule for the radial term follows directly
code: gaussian-profile-state
experiments: E-065, E-066, F-068
added: 2026-12-23, Claude
---

$$
\frac{\partial\log|\Psi|}{\partial R}-\frac1R-\frac13\Big|_{\parallel}=2\eta'_\parallel(0)\,|\mathbf a|\,\frac{\mathbf w\cdot\mathbf a}{\mathbf w\cdot C\mathbf a},\qquad \mathbf a=G^{-1}\mathbf e
$$

$$
C=(1+2\eta_\parallel(0))I+\sum_{j>2}\nabla\left[\eta(R_j)\mathbf d_j\right],\qquad
\text{pair term left on the input side: }\ \gamma\left(|G^{-1}\mathbf e|-1\right)
$$

**Symbols:** two electrons meet at separation $R\mathbf e$ in physical coordinates (bohr). $G$ is the $2\times2$ derivative of the map for their relative coordinate, $\mathbf a$ the direction before the map. $\eta$ is the backflow function, $\mathbf d_j$ the vector from spectator $j$ to the pair, $R_j$ its length. $\mathbf w$ is the gradient of the null combination of orbitals: drop one of the two equal rows, take the unit null vector of the rest, contract it with the orbital gradients. $\gamma$ is $1/3$ or $1$.

**What it says:** a polynomial backflow function with a non-zero slope at $R=0$ breaks the same-spin cusp by an amount that depends on direction. Moving the pair term to physical coordinates fixes the second error and leaves the first.

**The fix:** subtract $\eta'_\parallel(0)R(1-R/s)^3$ inside $s=0.08\,r_s$. The slope error drops from about .03 to below $10^{-6}$ per bohr in the median (E-065). This moves the nodes slightly.

The simple case without spectators and measured slopes of our states are on [pair-cusp-with-backflow](pair-cusp-with-backflow.md).

**Do not expect energy from it.** The conditional estimate of the saving is below $10^{-2}$ µHa per electron at $r_s=1$ and far less at 15 (F-068). Two like spins almost never get that close.

**Holds when:** $\mathbf w\cdot C\mathbf a$ is not near zero. Exact nodes and triple contacts are not covered.

**In the code:** [contact25.py bias](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/contact25.py#L30-L53), [wave_contact.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_contact.py); patch in [contact25.py prepare](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/contact25.py#L8-L18). In the note the radial formula shows a missing backslash (`gamma` for $\gamma$) at WAVES.md line 101.

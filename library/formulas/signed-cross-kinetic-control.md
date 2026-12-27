---
title: Signed kinetic control for a moved determinant and a smooth scalar correction
origin: ours
source:
models: HEG3D
status: derived
checked_how: Codex tested both anchor traces by finite differences, then measured the signed control on two independent 14/30 mixture runs, 2026-12-27
code: star14-paired
experiments:
experiment_log: X-heg14-star-pair
carries_to: HEG2D, Hchain
carry_tried: no
added: 2026-12-27, Codex
---

The [paired energy control](paired-energy-differences.md) normally needs two full local energies. A smooth scalar on the second determinant can require expensive Laplacians. The construction below uses its first derivatives only and allows the determinants to have different zeros.

**Trial states and units**

Write $P=D_0e^A$ for the baseline, $Q=D_1e^A$ for the changed determinant with the original scalar, and $S=Qe^u$ for the target. Here $D_0,D_1$ are real signed determinants, $A$ the reference log envelope and $u$ the smooth log envelope difference. In the electron gas with $N$ electrons and density radius $r_s$ in bohr, take all derivatives in $x=R/r_s$ for Cartesian positions $R$ in bohr. Set

$$
K=\frac{10^6}{2Nr_s^2},\qquad
V=\frac{10^6 V_{\rm Ewald}(x)}{Nr_s},\qquad
E_F=V-K\frac{\Delta F}{F},\qquad g_F=\nabla\log|F|.
$$

$V_{\rm Ewald}$ is the total potential including background in the scaled cell. $E_F$ is the local energy in µHa/e for $F=P,Q$.

**Sampling and gain**

Sample one density proportional to $M=P^2+e^{-2c}S^2$ with any fixed log offset $c$. Angle brackets below average under this mixture. Unlike the [two-bank bridge](two-trial-bridge.md), there is no fitted normalizer. Form

$$
w=P^2/M,\qquad v=e^{-2c}S^2/M,\qquad
h=\operatorname{sgn}(PS)\sqrt{wv}=e^{-c}PS/M .
$$

Apply the [positive-factor identity](reweighted-energy-identity.md) only from $Q$ to $S$. The population energy saving of $S$ over $P$ is

$$
G=\frac{\langle w E_P\rangle}{\langle w\rangle}
-\frac{\langle v(E_Q+K|\nabla u|^2)\rangle}{\langle v\rangle}.
$$

The second integrand is an energy estimator under $S^2$. Substituting it directly for the local energy of $S$ in a signed cross term would generally give bias.

**Signed control**

For $\mathbf j=Q\nabla P-P\nabla Q$, one has $PQ(E_P-E_Q)=-K\nabla\cdot\mathbf j$. Integrating $\nabla\cdot(e^u\mathbf j)$ gives

$$
C=\frac{\langle h[E_P-E_Q-K(g_P-g_Q)\cdot\nabla u]\rangle}
{\langle h\rangle}=0.
$$

The product form stays regular through simple zeros. Require real states with matching boundary signs, vanishing net flux including any contact boundaries, and nonzero signed overlap. At $u=0$ this reduces to the usual Hermiticity control up to the sign convention. Estimate $G-C$ with coefficient one fixed before sampling. Recompute all three ratios in every chain deletion. Report $G,C,G-C$ together, retaining sign disagreements and checking the overlap and delete-chain denominators. Small overlap can defeat the control. Bounded $w,v$ alone give no tail guarantee for a kinetic estimate.

**Implementation and evidence**

See [local terms](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.cpp#L97-L120), [mixture evaluation](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.py#L197-L203) and [joint statistics](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.py#L279-L304). In [X-heg14-star-pair](../../log/2026-12-27-X-heg14-star-pair-Codex.md) the two independent research runs at Γ, $N=14,r_s=30$, gave equal-run means $G=3.89\pm0.33$, $C=0.08\pm0.35$, $G-C=3.81\pm0.21$ µHa/e. Covariance matters. The controlled precision applies only to this difference. Heavy tails leave the separate kinetic balance checks weak.

Our inference is that the same integration by parts applies in HEG2D with matching real twists, or for a hydrogen chain with decay at infinity and the appropriate kinetic prefactor. Complex phases require a new derivation.

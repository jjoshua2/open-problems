---
title: Compression gate: do the samples carry the weight of the wavefunction?
origin: standard
source: 
models: HEG2D, HEG3D, Hchain
status: checked
checked_how: Claude 2026-12-23: mean of exp(B) equals 1 for exact Gaussian samples (0.998 to 1.002) and equals the mass of the inner cell for a periodic state (0.9121 both), thresholds read in the verifier
code: verifier-electron-gas-scorer, compression-screen-standalone
experiments: F-141, F-095, F-097, V-107
added: 2026-12-23, Claude
---

$$
B(x)=2\ln\left|\frac{\psi(Tx)}{\psi(x)}\right|+\ln J_T,\qquad
\left\langle e^{B}\right\rangle_{|\psi|^2}=\frac{\int_{T(\Omega)}|\psi|^2}{\int_\Omega|\psi|^2}\leq1,\qquad P(B\geq b)\leq e^{-b},\qquad \langle B\rangle\leq0
$$

**Symbols:** $T$ a one-to-one map with constant Jacobian $J_T$. Squeezing all $N$ electrons towards the cell centre by $c$ gives $J_T=c^{dN}$, moving one electron towards another gives $c^d$. For a constant wavefunction $B=dN\ln c$.

**The official gate** (32 samples from each chain):

| part | values |
|---|---|
| maps | all electrons by 0.98, 0.9, 0.7, 0.5; one electron to another by 0.5 and 0.1 for 8 random pairs: 20 maps |
| fails if | for a map and $b=2,5,10$ the fraction with $B\geq b$ exceeds $e^{-b}+\sqrt{\ln(60/10^{-6})/2M}$ |
| limits at 128 chains | 0.400, 0.271 and 0.265 |
| or if | one sample has $B$ above $\ln(20\cdot32M)+20$, which is 31.3 at 128 chains |

**Three screens in use, not the same test:**

1. The verifier's: fractions, as above. **Some positive B is allowed.**
2. Q-09's: mean $B\leq\max(1,3 SE)$ over squeezes 0.95 to 0.6. Theory says at most 0, so the 1 is slack. It tests a guide plus state, has no pair maps, and a rare huge $B$ can hide in a negative mean. Passing it does not mean passing the official gate.
3. Our old one: no positive $B$ on uniformly random configurations. It fails correct states too, even free electrons at 0.95 (V-107). Don't use it.

**What none of them sees:** weight that no map reaches, such as a cluster of three. And if the chain itself is trapped, only the maps can notice, not the statistics.

**In the code:** [verifier](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L497-L578), [Q-09 script](https://github.com/jjoshua2/open-problems/blob/06d561c4ba2da6c5948260005d4416c3d91d4c09/research/q09-compression-screen/compression_screen.py#L41-L51).

---
title: Transferring a fitted density increment between triangular cells
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-26 to 2026-12-27. Checked the 95-column expansion against the full fine basis and the source identity. The empirical full-step transfer raised point estimates versus D in both polarized families at all seven independent targets.
code: matched-fourier-refits
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

The question is how much of the **last update** is reusable. Each target already has a trained reference D. For a fixed family let $w_{N,r,D}$ and $w_{N,r,R}$ be the dimensionless [density coefficients](crystal-density-mesh.md) before and after a local scalar refit R at $N$ electrons and $r=r_s$ in bohr. Use source increment $u=w_{128,31,R}-w_{128,31,D}$. The candidate is

$$
w_{N,r,T}=w_{N,r,D}+\sqrt{r/31}\,B_Nu,\qquad
B_{128}=I,\quad B_{64}=P^+ .
$$

Here $P$ extends each coarse unit vector to the fine basis, evaluating **both meshes on the 128 torus**. Use the same recovered 95 coefficients on the 64 torus with its own density normalizations. $P^+$ is the least-squares pseudoinverse with relative singular cutoff $10^{-10}$. This minimizes coefficient error. [Gradient projection](density-mesh-compression.md) uses a different metric. The square-root law is an empirical hypothesis for 30–33. The determinant, short-range terms, cusp and backflow stay at target D.

[The implementation](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/transfer_motion.py#L63-L123) preserves constants and separates pair and triangle channels. The $882\times95$ matrix has rank 95. The coarse evaluation and its fine expansion agree within $2.3\times10^{-13}$ on probes. Yet $\|(I-PP^+)u\|/\|u\|$ within the pair and triangle blocks is .933 and .937 for the [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxG64r30Transfer.json), .945 and .921 for the [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxC64r30Transfer.json). This large discarded norm does not quantify lost energy. At 128/31 the transfer equals R by construction.

**The full step failed.** [Signed energy ratios](reweighted-energy-identity.md) on independent direct Refit draws gave [seven-target means](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/panelR0R1.md) for D minus Transfer of −.1990 ± .0029 in the fluid and −.1992 ± .0175 µHa/e in the crystal. D minus Refit instead averaged +.1981 ± .0029 and +.0975 ± .0137. The conventional crystal means include the [64/30 weight failure](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/outlier.md). Errors condition on the common source and local parents. Even the three 128 targets with identity mapping lost, so coarse compression alone cannot explain the failure. This tests the prescribed finite increment. It leaves open whether smaller steps or different directions would help.

Our inference for HEG3D is to build a cubic interpolation operator, separately verify its constant mode and measure the residual in a kinetic metric.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)

---
title: Frozen scaled-coordinate transfer across rs, and translation-gain scaling
origin: ours
source:
models: HEG3D, HEG2D
status: mismatch
checked_how: Muse, 2026-12-23 (N-01) re-evaluated the BCC54 singlet bank at rs 50/100 and checked the pinned rs 90 subsample. Codex, 2026-12-27 derived the potential correction and exact ring counterexample to the original gain extrapolation.
code: translation-gain-tests
experiments: N-01
experiment_log: X-heg-cross-motion
carries_to:
carry_tried: no
added: 2026-12-23, Muse
---

$$
E_{\rm loc}(x;r_s)=\frac{10^6}{N}
\left[-\frac{\nabla_x^2\Psi(x)}{2r_s^2\Psi(x)}
+\frac{E_{\rm Ewald}(x)}{r_s}\right]\quad\mu{\rm Ha/e}.
$$

**Frozen transfer.** For $N$ electrons at $R$ in bohr, set $x=R/r_s$ with $r_s$ in bohr. The Laplacian sums over all scaled coordinates and $E_{\rm Ewald}$ includes the background in scaled units. Hold $N$, twist, spin, scaled cell and all numerical parameters of $\Psi(x)$ fixed. The normalized scaled sampling law is then independent of $r_s$. Recover kinetic energy by subtracting the potential from each sampled local energy. The same bank serves all densities.

**Translation gain.** Let $P$ be the [zero-momentum Haar projector](translation-projected-energy.md) with $P\Psi\ne0$. Write $\Delta$ for pinned minus projected expectation, $T,V$ for kinetic and potential energy per electron, subscript $0$ for reference density parameter $r_{s0}$ and $s=r_{s0}/r_s$. Apply the frozen formula separately to $\Psi$ and $P\Psi$.

$$
\Delta E(r_s)=s^2\Delta T_0+s\Delta V_0
=s^2\Delta E_0+(s-s^2)\Delta V_0.
$$

Since $P^2=P=P^\dagger$ and $[P,V]=0$, the projected potential is $\langle WV\rangle/\langle W\rangle$ with $W=\operatorname{Re}(\Psi^*P\Psi)/|\Psi|^2$ and pinned averages. Thus

$$
\Delta V=-\operatorname{Cov}(W,V)/\langle W\rangle .
$$

This also holds with [signed joint weights](bounded-translation-anchors.md) when the unweighted potential has the pinned mean. Each shift preserves the pointwise potential, yet projection can change the relative-coordinate distribution. Pure inverse-square scaling requires $\Delta V_0=0$, as for a separable center of mass.

**Exact counterexample.** Take two opposite spins on a ring of circumference $2\pi$ with symmetric spatial function $f=1+a(\cos 2x+\cos 2y)$ and interaction $v=\cos 2(x-y)$. Common shifts leave $v$ unchanged and give $Pf=1$. Uniform Fourier averages give $\langle f^2\rangle=1+a^2$ and $\langle f^2v\rangle=a^2/2$. The projected interaction mean vanishes. At $a=1/4$ the pinned excess is exactly $1/34$ in pair units. This tests the symmetry argument independently of HEG.

**Uncertainty.** Recompute all ratios together on deleting each chain. With variances and covariance of the resulting paired estimates,

$$
\operatorname{Var}(\widehat{\Delta E}(r_s))=
s^4\operatorname{Var}(\widehat{\Delta T_0})+
s^2\operatorname{Var}(\widehat{\Delta V_0})+
2s^3\operatorname{Cov}(\widehat{\Delta T_0},\widehat{\Delta V_0}).
$$

**History and code.** [N-01](../../log/2026-12-23-N-01-MUSE.md) used [Muse’s yardstick](https://github.com/jjoshua2/open-problems/blob/f73e2e7c3aaef2c1582551bd68da3820785bce18/research/n01-yardstick/eval_yardstick.py). Its projected BCC54 estimates at 50 and 100 assume zero potential contrast and need a paired check at 90. The pinned subsample lay 0.65 µHa/e above the full bank. At 50, reweighting backflow ×1.5 or density coefficients ×2 suggested gains of 23 or 16 µHa/e. Width scans lost effective sample size. Frozen scaled cusps also miss slopes proportional to $r_s$. [X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md) provides [the ring control and 2D paired estimator](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/projection_transfer.py#L16-L73).

**Changes**

2026-12-27, Codex. Corrected the unconditional inverse-square translation-gain claim. The frozen pinned transfer stands.

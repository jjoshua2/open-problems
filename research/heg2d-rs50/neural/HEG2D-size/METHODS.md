# Continuing a trial across sizes

All cells here are square and periodic, at Gamma with closed shells. $L=r_s\sqrt{\pi N}$ in bohr. The source is the [previous minimal monotone carrier trial](../HEG2D-tangent/THEORY.md) at 30, itself derived from fitted inputs at 10 and 20. A spin-matched route uses 21 polarized or 26 balanced. The single-source route always uses 26 balanced. Target-size coefficients enter the reference energies only.

## Radial support and charge

Keep the source support $H=L_s/2$ in **physical length** at fixed density. Rebuild the Slater determinant at the new particle count. Keep the short-distance radial and displacement functions inside H and zero them outside. Relative to the source, the larger cell has new low wave numbers and a different ideal charge structure factor. Use $q=k r_s$ on squared shell indices 1, 2, 4, 5, 8, 9, 10 and 13. Count occupied ideal spin orbitals translated into occupied orbitals by that wavevector, divide by N and subtract from one to get $S_0$. Define

$$
B(q)=2\int_0^{H/r_s} z u_c(r_s z)J_0(qz)\,dz,\qquad
R(q)=-\frac12\left[\sqrt{S_0(q)^{-2}+8r_s/q^3}-S_0(q)^{-1}\right].
$$

The charge pair function is the mean of the two spin channels for a balanced trial, and the parallel one for a polarized trial. B is N times the Fourier coefficient of a radial pair function, by angular integration and $L^2=\pi N r_s^2$. R supplies a reference shape. For any vector v on the source mesh define $D(v)=R_t\,\mathrm{interp}_{q_s\to q_t}(v/R_s)$, linear with a constant ratio below the lowest source wave number. Zero-pad the source's four explicit p shells to eight.

The RPA inspiration is [Kwon, Ceperley and Martin, Eq. 5](https://people.physics.illinois.edu/Ceperley/papers/079.pdf). [Holzmann et al.](https://doi.org/10.1103/PhysRevB.94.035126) discuss recovering missing long waves by interpolation in finite-size QMC. [Chiesa et al.](https://doi.org/10.1103/PhysRevLett.97.076404) motivate treating long-range correlation separately. Here the proposed transformation produces parameters of a different finite trial. It makes no thermodynamic-limit energy correction.

**Normalization audit.** The registered [code](size_rule.py) implements the family below at $a=2$.

$$
N_t p_t=D(N_s p_s)+a[D(B_s)-B_t].
$$

An earlier interpretation that this exactly transfers the charge spectrum was wrong. The checkpoint uses $p_G(|\rho_G|^2-N)/2$ over **all** signed G. Summing one representative of each pair removes the half. The radial term contributes $B/N$ in that same half-space convention. Thus the true total to interpolate is $B+Np$, requiring $a=1$. An $a=0$ control continues only the explicit modes. [convention.py](convention.py) checks the two orbit sums directly and checks $B_t+N_tp_t=D(B_s+N_sp_s)$ by a second quadrature at 30. By linearity the normalized coefficients are the midpoint of the registered and modes-only coefficients, including after the common density step. The wavefunctions and all reported direct energies are unchanged. The registered model is an empirical overcorrection. The audit compares alternatives retrospectively. The earlier raw-RPA control also used the doubled convention.

## Changing spin and density

When polarizing the 26 seed, the first attempt kept the parallel radial and backflow functions. Next project the displacement on its spin-even part $\eta'=(\eta_\parallel+\eta_{\rm anti})/2$. Finally modify the parallel log-Jastrow by

$$
\Delta u=f\left[(u_{\rm anti}-u_\parallel)/2-C_{1/3}\right].
$$

Since the two bare slopes are 1 and 1/3, this change has zero contact slope. Subtract $a B_{\Delta u}/N$ from the eight p coefficients. This exactly cancels the change in the first eight shells only in the normalized convention. The registered route uses $f=1/2$, selected in [an exploratory scan](tail.json). It has no first-principles derivation. Use $f=0$ and keep both original spin channels for a balanced target.

Then set $t=r_s/30$. Scale H by t, keep the fractional backflow displacement fixed, and apply

$$
U_t=\sqrt t\,(U-C)+t C,\quad
C_\gamma(R)=-\gamma H\int_{\min(1,R/H)}^1(1-x)^2(1-12x+45x^2-66x^3+33x^4)^2\,dx .
$$

Each pair uses its own contact slope. Since the carrier is linear in slope and scales as t, the zero-slope spin perturbation scales as $\sqrt t$. This explains why [the implementation](half_spin.py) can evaluate it after the density step. The size transformation is made at 30. No commutation of RPA interpolation and density steps is assumed. The procedure keeps a finite cutoff in units of spacing. With eight modes fixed it will leave a growing band of unresolved wave numbers as N increases. The inherited orbital builder also has finite grid limits. Extensivity and cost at large N remain open.

## Individual costs and coupling

Use the [existing spectral amplitude and motion](../HEG2D-mixed/THEORY.md) at durations and amplitudes 1/2, 1. With first index for motion, savings are $M=E_{00}-E_{10}$, $A=E_{00}-E_{01}$, $G=E_{00}-E_{11}$ and $I=G-M-A$. These four contrasts share rows. The separate reciprocal update uses the full motion and coefficients $(p,1/p,0,0)$ with $p=1+r_s/20$. Its quarter correction adds the difference of the chord primitive $\gamma R\exp[-(4R/r_s)^2]$ between physical and original coordinates.

Let $h=\log t$. At h zero the input log-amplitude derivative is $(U+C)/2$. [density_path.py](density_path.py) supplies these two terms separately to [the existing derivative estimator](../HEG2D-tangent/tangent.py). For a corner with log weight l and integrand e,

$$
\dot E=\langle\dot e\rangle+\operatorname{Cov}(e,\dot l).
$$

Include explicit kinetic and Coulomb powers, scaled outer amplitude, change of soft-core width and input gradient and measure response. Check all four slopes against central differences on 32 rows. For $c=(M,A,I,G)$ and $s=\dot c$, set $\alpha=-s_I/I$. Continue $\log I$ and $c/I$ each to first order, then multiply.

$$
\widehat c(h)=e^{-\alpha h}[c+h(s+\alpha c)].
$$

This gives the measured derivative and preserves $G=M+A+I$ at every h. It allows individual costs to cross zero. It is a local approximation, with no bound on curvature. It needs a sampled reference at this size. The portable wavefunction itself needs no such sample. Forecast errors are chain jackknives and omit truncation error.

## Energy of the physical same-spin contact patch

The [previous determinant patch](../HEG2D-tangent/true_cusp.py) subtracts $\eta'_\parallel(0)R(1-R/b)_+^3$ from parallel backflow, $b=.08 r_s$. It removes the unwanted first derivative. It changes nodes. A direct energy difference on stored samples misses rare contacts entirely.

[contact_energy.py](contact_energy.py) integrates each like-spin pair radially along a fixed direction through its periodic midpoint with spectators fixed. Select all tags with preimage distance below window W. For each tag integrate the **difference of unnormalized densities** over $0<R<b$ with measure $R\,dR$, dividing pointwise by the number of active pairs there. Divide this integral by $\int_0^W R|\phi_0|^2 dR$ using the original sampling state. Average the sum of these ratios on original rows. Conditional integration cancels this denominator, and the inverse multiplicities sum to unity on the support of the change. W is below the half box. This gives a norm change and, replacing density by Dirichlet energy density, a numerator change. For the outer state include the forward map determinant, exponential weight, physical log gradients and bare potential. The saving is

$$
(E_0\Delta Z-\Delta H)/(Z_0+\Delta Z).
$$

This avoids a local-energy ratio across different nodes. Use 14 Gauss nodes in the denominator, 6 or 8 in the numerator. [Independent checks](contact_verify.py) use 24 and 10 on a subset of the .8 windows plus Cartesian checks near contact. This is a conditional estimate on archived ensembles, sensitive to spectator sampling and overlap. It does not measure global nodal quality.

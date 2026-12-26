# Full support with a second spin singlet

This is a different wavefunction. The following statements concern the analytic state in exact arithmetic on the fixed, balanced, open 102-site cell. They do not determine mixing or certify a floating-point score.

## Spin and signs

At fixed site charges, let the 2m singly occupied sites in chain order alternate between sets A and B, starting in A. Let k count down spins in A. In site order (up then down at each site) define

$$
b(x)=w(x)\,(-1)^k/\binom{m}{k},\qquad
w(x)=\exp(-g\sum_{i=0}^{101}Q_i^2),\qquad
Q_i=\sum_{j<i}(n_j-1).
$$

Here g is finite and nonnegative. Using prefixes ending at each site instead gives the same sum because the initial and final charges are zero. Empty and doubly occupied sites have spin zero. The case m=0 has b=w. For the verifier's down-first convention multiply by the parity of the number of crossed creation operators, $(-1)^{\sum_j n_{j\downarrow}\sum_{i\le j}n_{i\uparrow}}$. This includes the crossing on each doubly occupied site. At two sites the two singly occupied configurations both have coefficient −1 in down-first order when w=1.

Raising one spin has positive sign in site order. An output with m+1 up singles and l down spins in A receives m−l contributions from raising in A, and l+1 from raising in B. Their sum, up to the common charge weight, is

$$
(m-l)\frac{(-1)^{l+1}}{\binom m{l+1}}
+(l+1)\frac{(-1)^l}{\binom m l}=0.
$$

Hence $S^+b=0$ and $S_zb=0$, which together imply total spin zero. Any positive spin-independent weight on each charge pattern preserves the proof. A spin-dependent penalty generally does not.

## Size and energy

For a real singlet P and $\epsilon=2^{-250}$, the trial $P+i\epsilon b$ remains a singlet. Its squared amplitude is $P(x)^2+\epsilon^2 b(x)^2>0$ for every balanced configuration. Destructive interference is impossible. For each charge pattern, the number of spin assignments at k is $\binom m k^2$, so the spin sum of squared amplitudes for b is exactly $(m+1)w^2$. Thus

$$
\|b\|^2\le\sum_{m=0}^{51}(m+1)\binom{102}{2m}\binom{102-2m}{51-m},
\qquad \|\epsilon b\|^2 <1.238\times10^{-102}.
$$

The STO-6G Hamiltonian is real symmetric in this convention. The interference terms vanish in its expectation as well. Writing E for a normalized Rayleigh quotient,

$$
E(P+i\epsilon b)-E(P)=
\frac{\epsilon^2\|b\|^2}{\|P\|^2+\epsilon^2\|b\|^2}
[E(b)-E(P)].
$$

For the [logged integral norms](https://github.com/jjoshua2/open-problems/blob/e2a4c4a186b57dc1ef397217f89f11a868ef2458/research/hchain-102-multiplets/logs/integrals.log), take absolute nuclear energy ≤430 Ha, spatial one-body Frobenius norm ≤74 Ha and spatial two-body Frobenius norm ≤20 Ha. Each fermionic monomial has operator norm at most one. Cauchy–Schwarz on the entries, two spin choices for the first sum and four times the one-half prefactor for the second give $\|H\|\le 430+2(102)74+2(102)^2 20=431686$ Ha. Assuming those bounds and $\|P\|^2\ge0.99$, the absolute energy shift is below **1.08 × 10⁻⁹⁶ Ha total**. This is a conditional perturbation bound. No electronic integral, MPS or reported energy has been computed to that precision.

## Replay and numerical risks

Run `python3 bridge_audit.py` with the standard library. [The audit](bridge_audit.py) applies the signed fermionic raising operator directly in down-first Fock order to all balanced strings on 2, 4, 6 and 8 sites at g=0 and g=log 2. Every raised amplitude vanishes as a rational number. A separate charge enumeration checks the norm, including m=0. The H102 bounds use exact integer and rational arithmetic.

Keep both magnitudes in log space. Use half of logaddexp on twice the two log magnitudes and form the phase with atan2 after subtracting the larger log magnitude from each, retaining both signs. The worst prefix sum of squares is 88,451, attained by 51 doubles followed by 51 empty sites. Even at g=1/8, exponentiating the bridge itself there underflows float64. A finite log amplitude does not prevent overflow of ratios or rare huge local energies. The new bounded version below addresses this specific exponent range. Preserve the same signed amplitudes during burn, sampling and energy evaluation. In particular the old real-only kernel cannot be presumed valid for this complex state.

## Bounded version used by the JAX trial

In [build_bridge](state.py), replace the exponent cost $u=g\sum_i Q_i^2$ by $128u/(128+u)$ and use $g=1/8$. This weight is strictly positive, at most one, and spin independent, so the singlet proof and the energy bound are unchanged. Since $\binom{m}{k}\le 2^{51}$, the magnitude is bounded below by $2^{-301}e^{-128}>e^{-337}$. For $\|P\|\le 2$ the maximum magnitude is below 3. Even a squared amplitude ratio then has a log magnitude less than 677, inside the normal float64 range. This is an analytic dynamic range bound for balanced inputs. Cancellation in the MPS contraction and an implementation that reconstructs very small components via phase angles can still lose precision. A bounded ratio can still be far too large for a reliable variance estimate.

The audit evaluates both states through serialized JAX calls. Its bridge reference uses explicit Fock inversions, binomial integers and unscaled complex arithmetic. Four additional rows have the largest charge excursion or the maximum number of single occupations. All 3,076 outputs were finite with relative amplitude errors below $10^{-13}$. Relative error here is measured on the complex amplitude, so it cannot resolve an imaginary part far smaller than the real part. This limited test establishes neither mixing nor local-energy accuracy.

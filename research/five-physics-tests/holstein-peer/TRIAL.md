# Independent transfer calculation for the integer Holstein trial

I used only the tensor file, charge and oscillator conventions and proposed lengths for the independent contraction. I did not read the author's implementation or results before the check. The later long-block extension uses the same tensor. Its purpose is a tighter mathematical bound for the [peak bracket](PEAK.md).

The input [trial6.json](../holstein/trial6.json) has SHA-256 bce0506979d59175f5d57f9ddbe627d5edb8d9a66d9fa651ba2307f53cfcf102. The [Python check](independent.py) uses integer arithmetic throughout. The oscillator basis consists of legitimate displaced states of the full oscillator. Only the trial amplitude has finite support in this basis.

## State and number

Take even open length $L$ and index sites starting at zero. For electron occupation $n_i$ set $s_i=n_i$ at even sites and $s_i=1-n_i$ at odd sites. Let

$$
 a_i=(-1)^i(b_i+g/2),\qquad |j\rangle_i=(a_i^\dagger)^j|0\rangle_{a_i},
 \qquad \langle j|k\rangle=j!\,\delta_{jk}.
$$

At $g=3/2$ use the coefficient $(A[s_0,j_0]\cdots A[s_{L-1},j_{L-1}])_{1,1}$ in the ordered occupation and oscillator basis. The six charges are $(-1,0,0,1,1,2)$ with zero-based boundary index 1 at each end. Every nonzero tensor entry obeys $q_{\rm left}+q_{\rm right}=s_i$. Summing with alternating signs cancels every interior charge and the boundary charges vanish. Hence $\sum_i(-1)^i s_i=0$, giving exactly $L/2$ electrons. The checked positive norms below ensure a nonzero vector.

## Local energy and hopping

The completed square is $B_i=b_i+g n_i=(-1)^i[a_i+g(s_i-1/2)]$. For the action of $4B_i$, drop the site sign in a squared norm. The new coefficient tensor is

$$
 C[s,j]=4(j+1)A[s,j+1]+(6s-3)A[s,j],
$$

where a missing tensor is zero. This directly measures the positive number form and includes every matrix element on the trial. The constant from completing squares, scaled by 16, is $-18L$ at half filling.

A nearest-neighbor hop has electronic matrix element $-1$ in the Hamiltonian because the fermionic signs from the preceding occupations cancel. In the staggered $s$ labels the move is $00\leftrightarrow11$. Oscillator bases are independent of occupations. The two directions have equal real expectations, so it suffices to double the $00\to11$ contraction.

With paired virtual indices (ket and bra), define local transfer matrices

$$
 I=\sum_{s,j} j!\,A[s,j]\otimes A[s,j],\qquad
 C_2=\sum_{s,j} j!\,C[s,j]\otimes C[s,j],\qquad
 F=\sum_j j!\,A[0,j]\otimes A[1,j].
$$

Use row vectors $z,t,p$ for norm, energy times 16, and a pending hop. Initialize $z$ as the indicator of $(1,1)$ and $t=p=0$. The updates are simultaneous,

$$
 z'=zI,\qquad
 t'=tI+z C_2-18 z'-32 pF,\qquad
 p'=zF.
$$

The energy per site is $t_{1,1}/(16L z_{1,1})$. The use of a constant per site is only needed for the full even-length contraction. The script independently enumerates the two-site wavefunction, using the linear oscillator term and both hopping directions, to check the two-site transfer result exactly.

## Arithmetic and checks

The first pass carries all integers without scaling through 1,024 sites. The long-block check stores integer lower and upper bounds for each component of each vector scaled by

$$
 2^{128}\left(36769759670685500\right)^{-L}.
$$

The fixed positive divisor only affects interval width. Multiplication by each signed matrix coefficient selects the appropriate endpoint. Floor and ceiling after division give inclusion by induction. For a negative energy numerator and a positive norm denominator the upper ratio uses both upper endpoints. At 1,024 sites the ratio enclosure also contains the independently retained exact quotient. All tabulated energies are rounded upward at $10^{-12}$ and the derived lower bounds are rounded downward.

| $L$ | Upper energy per site | Lower $D(1.5)$ | Lower $D(1.5)-D(2)$ |
|---|---|---|---|
| 32 | −1.401618444131 | 0.065291399071 | 0.004282501796 |
| 128 | −1.408932283039 | 0.072605237979 | 0.011596340704 |
| 1,024 | −1.411065486087 | 0.074738441027 | 0.013729543752 |
| 32,768 | −1.411360706151 | 0.075033661091 | 0.014024763816 |

The final row also gives $D(1.5)-D(0.5)\ge0.025709569958$. These comparisons use the prior separable floor $-1.336327045060$ and the archived cost ceilings in the [audit](README.md). No estimate of the energy between block lengths is used. Tiling a fixed block gives the same energy per site because the number in each block is sharp and cross-block hopping has zero expectation. The limiting-density argument in the audit covers remainders.

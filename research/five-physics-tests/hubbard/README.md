# Which kinetic contribution survives in a long chain?

Take the repulsive Hubbard chain at half filling, even length $L\ge4$, open or periodic, $t=1$, nearest-neighbor hopping $K$ including its minus sign, and $H=K+UD$. Here $D$ counts doubly occupied sites. The numerical runs use equal spin populations. The analytic argument below is a new follow-up to the data and has not been externally refereed.

Let $P_m$ project onto exactly $m$ doubly occupied sites, and $p_0=\langle P_0\rangle$. One hop changes $m$ by 0 or ±1. Two different fractions of the **signed kinetic expectation** are

$$
 f_0=\frac{2\operatorname{Re}\langle P_0K(1-P_0)\rangle}{\langle K\rangle}
     =\frac{2E p_0}{\langle K\rangle},
 \qquad
 f_{\rm change}=\frac{\langle[D,[D,K]]\rangle}{\langle K\rangle}.
$$

The first identity uses the eigenvalue equation and $P_0 K P_0=0$. The second numerator keeps all hops with $(\Delta D)^2=1$. It is also twice the real even-to-odd $D$ matrix element. Each hop can be classified by the two endpoints alone. These ratios describe coherent energy contributions, with no probabilistic interpretation of the signed terms needed.

## Measured size dependence

| Ring at U = 4 | Global $f_0$ | All changing hops $f_{\rm change}$ |
|---|---:|---:|
| 6 | 0.51818 | 0.82879 |
| 10 | 0.33785 | 0.84544 |
| 14 | 0.21641 | 0.85243 |

The endpoint drift from 6 to 14 sites is smaller in the second column of fractions at **all five couplings**. For open chains at U = 4, 4 to 14 sites gives 0.80234 → 0.24534 and 0.92111 → 0.87266. The two U = 4 global controls pass within 1e−6. The [full panel](summary.csv) includes other shell classes. P4, P8 and P12 at zero coupling are intentionally missing because their free shells tie. Finite response values and a small residual alone cannot determine a bulk limit.

## Analytic size separation

Let $e=-E/L$, $k=-\langle K\rangle/L$, and $d=\langle D\rangle/L$ in a ground vector. For fixed $U\ge0$ we have $k=e+Ud\ge e\ge c$ where

$$
 c=(\sqrt{U^2+16}-U)/4>0 .
$$

Indeed tile disjoint two-site singlets. The covalent singlet and symmetric ionic pair have Hamiltonian with diagonal 0 and U and off-diagonal −2 in an appropriate gauge, giving this energy saving per site. Inter-dimer hopping has zero expectation.

At half filling the number of holes equals $m$ in sector $m$. A preserving hop exchanges a single occupation with a hole or a double occupation. There are at most $4m$ choices, two neighbors per defect. A decreasing hop moves from a doubly occupied site to a hole, with at most $4m$ choices including spin. An increasing hop has at most two choices per bond. Since every matrix element has absolute value at most one, the maximum row and column sums give

$$
 \|P_mKP_m\|\le4m,\qquad
 \|P_{m+1}KP_m\|\le\sqrt{8L(m+1)} .
$$

These bounds are insensitive to the fermionic signs at the seam.

**Global contribution.** Write $Q_m=\sum_{j\le m}P_j$. For vectors supported there, the diagonal blocks cost at worst $-4m$ and the two adjacent block bands cost at worst $-2\sqrt{8Lm}$ by Cauchy–Schwarz. The repulsion is nonnegative. Therefore with $\alpha=c^2/256$ and $m+1\le\alpha L$, the restricted $Q_m(H-E)Q_m$ on its range is at least

$$
 L(c-4\alpha-2\sqrt{8\alpha})\ge2L\sqrt{8\alpha}.
$$

The inequality uses $0<c\le1$. Project the eigenvalue equation into this subspace. Its only source from outside is $P_m K P_{m+1}\psi$ of norm at most $L\sqrt{8\alpha}\|P_{m+1}\psi\|$. Thus $\|Q_m\psi\|\le\|Q_{m+1}\psi\|/2$. Iterating gives

$$
 p_0\le4^{-\lfloor\alpha L\rfloor},\qquad 0\le f_0\le2p_0 .
$$

So the global contribution vanishes exponentially for every fixed finite repulsion. This conservative rate is uninformative at the plotted sizes.

**All changing hops.** Put $\kappa_L=-\min K/L$ at this filling. Then $k\le\kappa_L$ and $e\ge\max(c,\kappa_L-U/4)$. For the latter use a product of up and down free ground determinants with site occupations 1/2 per spin. On a ring choose plane waves and on an open even chain use sublattice pairing with no zero mode. The preserving block bound gives for $U>0$

$$
 f_{\rm change}\ge1-\frac{4d}{k}
 =1-\frac4U(1-e/k)
 \ge 1-\frac4U\left(1-\frac{\max(c,\kappa_L-U/4)}{\kappa_L}\right)
 \ge 1-1/\kappa_L.
$$

Filling the free dispersion $-2\cos p$ for both spins gives $\kappa_L\to4/\pi$ for either boundary. Hence the lower limit of the changing fraction is at least $1-\pi/4$ for every fixed positive U. At U = 4 the dimer improves this to **$\pi(\sqrt2-1)/4>0.32532$**. This does not predict 85% in the bulk. It proves that a disappearing global signal can coexist with an extensive contribution from charge fluctuations.

## Replay

Run in a scratch copy, with one BLAS thread. For open 14, the hopping matrix has nonpositive off-diagonal entries and connects all configurations of the fixed populations. Its unique positive ground vector is invariant under reflection, species exchange and simultaneous occupation complement, which all preserve $D$ and the matrix in this sector. The reduced code uses 1,476,092 orbits for 11,778,624 configurations. The SciPy cast warning in O14.log concerns a diagonal of small nonnegative integers represented exactly in binary64.

    for b in P O; do for L in 4 6 8 10 12 14; do python kinetic.py $L $b > "$b$L.log" 2>&1; done; done
    (cd .. && python summarize.py)
    python bounds.py

The [count check](bounds.log) exhausts every half-filled occupation pattern through ten sites, tests all 57 panels against the identities and bounds and reports the matched drifts. The analytic rate follows from the block estimates above, independently of the numerical check. The next test is a tighter bound from charge-preserving kinetic energy at fixed defect density.

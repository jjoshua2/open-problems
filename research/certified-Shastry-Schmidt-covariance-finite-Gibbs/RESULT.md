# Sharper two-producible Shastry–Sutherland floor and finite Gibbs entanglement witness

A short exact analytic refinement of the existing [triangle and arbitrary-pair class proof](https://github.com/jjoshua2/open-problems/blob/31995e125654f58fb58073a7921a81e4e0eef5ed/research/certified-shastry-hierarchical-8x8-upper/README.md#state-class-exclusion-with-direct-exact-analytic-proof) strengthens the class floor at (g=J/J_d=4/5) from (-41/100) to (-2449/6400=-0.38265625) in units (J_d) per site. It uses the already certified finite trial uppers, not new wavefunctions or energy optimizations, and establishes sufficient finite-temperature entanglement-depth thresholds for seven literal catalogue geometries. The argument is a class lower inequality, not the exact class infimum or a bound on the full ground energy.

## Exact class inequality

Write the state as an arbitrary pure product over one- or two-site factors, then extend by linearity to convex mixtures of such products with varying partitions. For site spin means (m_i), cross-factor expectations factor. The classical mean-field part on the compatible periodic Shastry graph is bounded by the exact triangle completion
$$
 \tfrac12 m_i\cdot m_j+g(m_i+m_j)\cdot m_k
 =\tfrac14|m_i+m_j+2g m_k|^2-\tfrac14(|m_i|^2+|m_j|^2)-g^2|m_k|^2.
$$
Every diagonal is split in two, every axial edge occurs once, and every site is tip of one triangle and endpoint of two. Therefore the classical contribution is at least (-A\sum_i|m_i|^2), (A=1/2+g^2).

For a pure two-site block the Schmidt form gives equal mean magnitudes (m) and (t=\sqrt{1-4m^2}\in[0,1]). In local Schmidt frames the covariance matrix of physical spins has diagonal entries (t/4,-t/4,t^2/4), so its singular-value sum is ((2t+t^2)/4). Independent local spin rotations preserve these singular values; the trace is bounded below by minus their sum. The interaction weight of the pair is in ([0,1]) at (0\le g\le1), including zero for an absent bond. Splitting the resulting correction over both sites gives a lower contribution
$$
 -\frac A4-\frac t4+\frac{g^2t^2}{4}.
$$
A singleton has (t=0) and obeys the same inequality. At (g=4/5) the exact completed square is
$$
 -\frac{2449}{6400}+\frac4{25}(t-25/32)^2.
$$
This retains the exact covariance, avoiding the previous tangent relaxation. For compatible induced open setup-B boxes the independent global SU(2) twirl of each copy preserves all internal expectations and kills inter-copy mean products; mixtures remain two-producible. Tiling such twirled copies in a compatible periodic parent transfers the bound to the open box. No assumption of nearest-neighbor pair partitions is needed.

## Seven finite Gibbs states

For the finite Gibbs state the free-energy variational principle and pure admissible witness yield (F_T/N\le U); entropy obeys (S_T/N\le k_B\log2). Hence (E_T/N\le U+k_BT\log 2). With (log 2<7/10) (the first four exponential terms already show (e^{7/10}>2)), (k_BT/J_d\le (10/7)(-2449/6400-U)) is sufficient for strict exclusion of the class, including the endpoint and (T=0). The upper (U) is a rigorous physical/site upper from the cited existing proof, not a Monte Carlo estimate.

| Literal instance | Certified physical U | Exact sufficient (k_BT/J_d) | Rounded down |
|---|---:|---:|---:|
| ShastrySutherland/square_64_P_J0.8_Jd1 | -12817209/31250000 | 13747219/350000000 | .03927 |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -655736149/1562500000 | 462686067/8750000000 | .05287 |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -310245383/750000000 | 46506391/1050000000 | .04429 |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -1255736149/3062500000 | 670811067/17150000000 | .03911 |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -430736149/1000000000 | 6868557/100000000 | .06868 |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -178995383/421875000 | 561992881/9450000000 | .05947 |
| ShastrySutherland/square_400_O_J0.8_Jd1 | -655736149/1562500000 | 462686067/8750000000 | .05287 |

The 64 periodic input is the wrap-safe exact rectangle [certificate](https://github.com/jjoshua2/open-problems/blob/caad034cb0800832402f399a98fadf18e966e5f6/research/certified-Shastry64-J08-rectangle-polynomial/RESULT.md); the other six are the [exact mixed-tile finite certificates](https://github.com/jjoshua2/open-problems/blob/4ca262d79fdb5a428f229beb01de3780b3f3669a/research/certified-Shastry9-fixed-mixed-tile-first-uppers/RESULT.md). The seven sufficient thresholds improve the earlier finite ground-state-only claims. They are not critical temperatures, measured phase boundaries, infinite-volume Gibbs results, or a new ground-energy certificate.

## Exact transfer across coupling and compatible sizes

When (g\in[151/200,1]), the minimizer (t=1/(2g^2)\) lies in ([0,1]). The analytic lower floor is
$$
 C(g)=-1/8-g^2/4-1/(16g^2).
$$
A product of empty 2x2 plaquette singlets gives (U(g)=-g/2) on compatible even square tori of side at least four and literal simple graph, and on induced open setup-B boxes admitting the same plaquette tiling and twirled embedding. The class margin (Delta(g)=g/2-1/8-g^2/4-1/(16g^2)) is positive at (151/200) by exact fraction (1274799/3648160000). Its derivative ((1-g)/2+1/(8g^3)>0) throughout this interval. Consequently (k_BT/J_d\le (10/7)\Delta(g)) suffices for depth at least three for every compatible finite size in this interval; at (g=4/5) the unchanged bare product alone gives (111/4480\approx.0247768). The uniform bare-plaquette threshold for the whole band is at least 1274799/2553712000 (approximately 0.0004992). No claim covers other geometries or the thermodynamic critical temperature.

This is a refinement of a known energy-witness approach (see Gühne and Tóth, Phys. Rev. A 73, 052319), not a new general entanglement-detection principle. Root exact fractions checked in CHECK.py; [independent mathematical proof review](Shastry-schmidt-sharper-floor-finite-Gibbs-independent-proof-review-2027-01-02.md) and [separate exact arithmetic script](Shastry-schmidt-sharper-floor-finite-Gibbs-independent-exact-arithmetic-2027-01-02.py) reproduce the result, with no new model computation or official record.

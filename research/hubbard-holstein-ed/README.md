# Deterministic Hubbard-Holstein variational bound

Instance: **HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5**.
The 8-site open chain, with 4 up and 4 down electrons, t=1, U=8, ω=1/4, g=1/2, is defined in [QMBL's instance JSON](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5.json). The QMBL convention is total energy (divide by eight for per-site energy):
H=−∑_{i=0}^6∑σ(c†_{iσ}c_{i+1,σ}+h.c.)+8∑_i n_{i↑}n_{i↓}+ω∑ b_i†b_i+g∑ n_i(b_i†+b_i).
There is no phonon zero-point term; coupling is to full density n_i=n_i↑+n_i↓.

The previous reported BE3 bootstrap embedding value −10.4208 total (Islam, Bierman & Liu, JCP 164, 124111 (2026), doi:10.1063/5.0320786) is explicitly an **approximate, nonvariational** calculation with phonons at coherent-state mean-field level; it is neither an exact answer nor a lower bound. No variational row existed when checked. Our cap-0 displacement-vacuum control independently obtains −10.4208314000, nearly identical to BE3. Enlarging the phonon subspace yields a genuine variational gain 0.01620074 total (0.00202509/site) over that cap-0 state. We do not claim a lower bound or exact ground-state energy for the full infinite phonon Hilbert space.

## Bounded subspace and deterministic evaluation

Displace every oscillator by the common density-one shift b_i=a_i−g/ω. This is a unitary displacement of the oscillator Hilbert space, not a Hamiltonian approximation. In the fixed N_e=8 sector it gives
H'=H_Hubbard+ω∑ a_i†a_i+g∑(n_i−1)(a_i†+a_i)+(L−2N_e)g²/ω.
The last term is −8 for this instance. With uniform displacement there is **no hopping renormalization**, since the shift is independent of the electronic configuration. The electron sector has C(8,4)^2=4900 basis determinants, and all are included without symmetry restriction. The phonon subspace contains every nonnegative occupation vector (m_0,...,m_7) with total m_i ≤ M (where total means ∑m_i). Its dimension is C(8+M,M). Nested cap M therefore yields upper bounds by Rayleigh–Ritz. Hopping uses the exact open-chain nearest-neighbor fermion sign (within each spin block adjacent sites have no intervening modes, and the other spin block only produces canceling parity). The diagonal phonon energy and all upward/downward matrix elements g(n_i−1)√(m_i+1) are included whenever endpoints both lie inside the finite subspace; omitting transitions outside is exactly projection, not dropping terms inside.

Numerically determine the minimum projected eigenvalue by ARPACK symmetric eigsh using matrix-free C++ multiplication. The resulting vector is remeasured via Rayleigh quotient, with residual, independently tested matrix action, and random-vector Hermiticity checks. The final cap sequence in total units:

| Total displaced cap M | Full dimension | E total |
|---:|---:|---:|
| 0 | 4,900 | −10.4208314000 |
| 1 | 44,100 | −10.4365989901 |
| 2 | 220,500 | −10.4370110783 |
| 3 | 808,500 | −10.4370314126 |
| 4 | 2,425,500 | −10.4370321097 |
| 5 | 6,306,300 | −10.4370321410 |

The final dimension is 6,306,300; cap5 residual ≈2.61×10⁻⁹ total, final truncation gain ≈3.12×10⁻⁸ total. The last change is observed convergence, not a bound on the untruncated error.

## Literal rational variational certificate

For extra reproducibility we certify the energy of a rational trial in the actual displaced subspace, not just a floating eigenvalue. Represent each phonon vector by the unnormalized monomial state ∏(a_i†)^m_i|0>, whose exact norm squared F_m=∏m_i! is an integer. For normalized numerical eigenvector v_{e,m}, choose integer coefficients C_{e,m}=round(10¹⁰ v_{e,m}/√F_m). Such rounding merely selects a rational trial; none of the exact verification relies on its accuracy or on the eigensolver. The overall factor 10¹⁰ cancels.

The trial's norm numerator is N=∑_{e,m}F_m C_{e,m}². Compute four times its Hamiltonian numerator, E4, using integers:
- Diagonal entries: F_m C² [4U D_e + 4ω∑m_i + 4 offset].
- Directed electronic hopping e→e′, same m: −4 F_m C_{e,m} C_{e′,m}.
- Each allowed phonon raising bond m→m+e_i, same electron configuration, with reverse included: 8g (n_i−1) F_{m+e_i} C_{e,m} C_{e,m+e_i}.

The latter follows because a_i† raises an unnormalized monomial with coefficient 1, and the squared norm of the raised monomial is F_{m+e_i}. All coefficients in E4 are integers here. Python Fraction evaluates E4/(4N) exactly and rounds upward to nine decimal places to give the certified energy upper endpoint. For the fixed seed and cap5, exact Rayleigh is −57983511906701166159/5555555556754517096, yielding the exact rational upper bound −521851607/50000000 = **−10.43703214 total**, or −1.3046290175/site. This proves only an upper bound on the true ground, not a lower bound. If another machine's floating solver creates slightly different integer coefficients, the exact contraction still independently proves whatever upper it prints.

The signed 128-bit accumulators are bounded before use. In the supported certification range L≤8, M≤7, all F_m≤7!=5040, |C|≤10¹⁰, and all input scaled interaction/coupling/offset magnitudes ≤10000. Every term of the numerator is bounded by |C|max² maxF times its absolute local coefficients. The sum of absolute coefficients for a row is bounded above by |4U|L+|4ω|M+|4offset|+16L+2L|4g|. Multiplying this by dimension gives an explicit upper bound for the absolute sum of all intermediate signed terms, checked to be below 2^126. A separate bound on 4N is checked below 2^126. Thus signed 128-bit accumulation, parallel reductions (all intermediate subsets of the same absolute sum), and positive norm scaling cannot overflow. All arithmetic leading to the quotient is exact; only selection of trial coefficients used floating point.

## Independent controls

`test_holstein.py` constructs explicit projected Fock matrices with independent creation/annihilation signs for L=2,3,4, including the oscillator basis, and tests a random matrix action in each. Differences observed ≤5.01×10⁻¹⁶. An independent **undisplaced** vs displaced L=2 cap12 energy control agrees to 3.55×10⁻¹⁵, verifying the energy offset and coupling convention. `test_holstein_exact.py` uses pure Python Fraction for independently generated random integer coefficients on 24-, 180-, and 1260-dimensional sectors, with explicit unnormalized creation/annihilation coefficients and exact factorial inner products. All three exact rational Rayleigh quotients equal the C++ certificate exactly.

## Reproduce

Requires Python 3.12 with NumPy/SciPy, C++ compiler with OpenMP and signed 128-bit support, on CPU. No network, training data, or checkpoint is used. Compile and run in this folder:
```
g++ -O3 -march=native -fopenmp -fPIC -shared holstein.cpp -o holstein.so
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python test_holstein.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python test_holstein_exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 python holstein.py --m 0 1 2 3 4 5 --certify --out holstein_certified.json
```
The full cap sequence took under a minute with 3 CPU threads on our cloud runtime. Exact calculation regenerates integer coefficients locally; no large state file is required. The shared library build artifact is not part of the submission. Logs include all cap energies, residuals, and exact quotients.

# Two changes of ground-state spin on the 4 × 3 torus

**Computer-assisted finite-cell result, 26 December 2026.** Consider six electrons on the periodic 4 × 3 square lattice with $t=1$, $t'=-3/10$ on both diagonals and $U\geq0$. There are exactly two ground-state crossings. The following are strict rational enclosures in units of $t$.

| Crossing | Strict lower bound | Strict upper bound | Ground spins at equality |
|---|---:|---:|---|
| $U_1$ | 4.80578755083866 | 4.80578755083867 | 0 and 2 |
| $U_2$ | 11.51494702656241 | 11.51494702656242 | 2 and 3 |

The ground spin is **0 below the first crossing, 2 between them and 3 above the second**. There is one ground multiplet in each open region and exactly the two indicated multiplets at a crossing. In the last region the total energy is $-56/5$, or $-14/15$ per site, also attained at $U_2$. These statements include all repulsive U for this one finite Hamiltonian. They do not identify a bulk phase or the spin of either 1/8-hole entry.

The [two-curve certificate](FIRST_CURVE.md) now extends this spin sequence to every diagonal hopping between −.35 and −.30 on the same torus.

This example came from the [largest relative miss of an error forecast](GAP.md). The original closed-shell trial stays in the wrong symmetry block throughout the last two regions, even after arbitrarily many powers of H. The [spin scan](SPIN_SCAN.md) tests how often a change of starting sector helps on other cells.

[Block construction and first certificates](FERRO.md) · [Positive margins](interval_positive.csv) · [Trial inequalities](interval_trials.csv) · [Rational crossing checks](refined.csv) · [Full-space audit](interval-audit.log)

## Reduction and test used throughout

Use the balanced 3+3 population. All total-spin multiplets occur here once per copy. The [integer construction](ferro.py) splits the 48,400-dimensional space into 16 invariant blocks. We use their zero-based indices. Block 0 is ++++, block 6 is +--+, and block 7 is +---. Write $E_i(U)$ for the minimum eigenvalue in block i. Each is nondecreasing and concave, being the minimum of affine Rayleigh quotients with slopes equal to nonnegative double occupancies.

Three fixed vectors serve as spin witnesses, $p_0,p_6,p_7$. They have spins 0, 2, 3 respectively. The first is the closed shell, the second is obtained by spin lowering the 5+1 nested determinant, and the last is the saturated vector $f$. The [full-space audit](interval_audit.py) checks their block membership and $S^-S^+p_i=S_i(S_i+1)p_i$ using integers. It also checks the signed bases together form an orthogonal basis, each column space is invariant under both T and D, and $H f=-11.2 f$ identically. The spin-independent Hubbard Hamiltonian and these blocks commute with total spin squared. Exchanging the two spin lists acts up to a fixed sign as a global spin flip at fixed populations.

For a threshold C, **exclusion** means every Rayleigh quotient exceeds C. An exclusion **with pin** means this holds on the hyperplane orthogonal to the indicated vector. Consequently at most one eigenvalue in the block can be at or below C. If one occurs, it is simple in that block and has the pin's spin, since a different spin would be orthogonal. The test adds a rank-one form in coordinates as in [the certificate](FERRO.md). For the saturated vector, a coordinate pin $zz^T$ gives the same conclusion using the known kernel when testing $C=-11.2$.

We verify strict positivity by checking integer Gram residuals for diagonal dominance. The factor is suggested using floating point. All decisive Gram products in the second checker and the interval extension use signed 128-bit accumulation. Integer trial inequalities, moments and residual bounds use Python integers and rational arithmetic. **Between two tested endpoints the same exclusion holds at the line joining their thresholds**, on any common subspace, by linearity of H. An unpinned test also holds on any pinned subspace.

## Covering the entire half-line

For $0\leq U\leq7$ use the continuous piecewise linear ceiling C joining the following knots. Each exclusion is strict except for the stated free endpoint.

| U | C, total energy | Blocks allowed one direction each | Check |
|---:|---:|---|---|
| 0 | −13.2 | 0 | Closed shell −13.6, one-particle gap .4, next energy ≥ −13.2 |
| 3 | −12 | 0 | [Integer tests](integer_margins.csv) |
| 5 | −11.5 | 0, 6 | [Interval tests](interval_positive.csv) |
| 7 | −11.3 | 6 | [Integer tests](integer_margins.csv) |

At zero the three lowest spatial orbitals have energies −2.8, −2 and −2. The next is −1.6 by the periodic dispersion. With both spins filled, the free ground state is unique. The upper bounds on the successive segments come from fixed integer trials in block 0 at parameters 2 and 4, then block 6 at 6. In each segment the one trial's affine quotient lies strictly below C at both ends. See [all 13 endpoint inequalities](interval_trials.csv). Therefore the ground energy stays below C. Up to 3 only block 0 can win. From 3 to 7 only blocks 0 and 6 can win, with the stated spin and multiplicity in each.

For $U\geq7$ use $C=-11.2$, the energy of f. At 7 the [additional tests](interval_positive.csv) exclude every block except 0, 6 and 7, and exclude the complements of the pins in 6 and 7. These statements persist by monotonicity. On $[7,9]$, $E_0(U)\ge E_0(7)>-11.3$ while $E_6(U)\le E_6(9)<-11.3$ by an integer trial. For $U\ge9$, $E_0(U)\ge E_0(9)>-11.2$. This leaves only the block-6 minimum and the fixed saturated level.

## Why there is just one early crossing

Let $A=2519615/524288$, $B=2519618/524288$, $c_A=-61002062/5242880$ and $c_B=-61002057/5242880$. The [extra exclusions](interval_positive.csv) and [trial coordinates](interval_0.csv) give $E_0(A)<c_A<E_6(A)$. The same block-0 trial at 3 is strictly below −12. Interpolate this trial's affine quotient against the exclusion line in 6 between 3 and A. Block 0 wins throughout. Similarly $E_6(B)<c_B<E_0(B)$ and the [same block-6 trial](interval_6.csv) at 7 is below −11.3. Block 6 wins from B through 7.

On $[A,B]$ the same trials give $E_0(B)<-11.635$ and $E_6(A)<-11.635$. Exclusions give $E_0(7)>-11.3$ and $E_6(4)>-11.75$. By concavity every secant slope of $E_0$ inside this interval is greater than $.335/(7-B)>.1526$. Every corresponding slope of $E_6$ is less than $.115/(A-4)<.1428$. Hence $E_0-E_6$ is strictly increasing there. The opposite signs at A and B give exactly one zero.

## Why there is just one late crossing

The [saturation witnesses](FERRO.md) give $E_6(6037148/524288)<-11.2<E_6(6037149/524288)$. Monotonicity rules out any crossing outside those endpoints for $U\ge7$. Two distinct equalities inside would force a zero secant slope followed by a positive one, contradicting concavity. This proves the claimed sequence without extrapolating between a grid of numerical eigensolves.

## Refinement with rational residuals

For a normalized trial in one block, let r be its Rayleigh quotient, v its energy variance, and C a lower bound on that block's second eigenvalue, with $r<C$. Then its lowest eigenvalue e satisfies

$$
r-\frac{v}{C-r}\leq e\leq r .
$$

Indeed $(H-e)(H-C)$ is positive semidefinite on this block. Taking the expectation and expanding gives $v\geq(r-e)(C-r)$. For both early blocks use the ceiling $-12+(U-3)/4$ on $[3,5]$. For the late comparison we certify a stronger exclusion in block 6 at 11 with pin and threshold −11.1. It persists for larger U. The competing energy −11.2 is exact.

[Three integer witnesses](refine.py) give rational r and v at the four decimal endpoints. They are computed using the block metric $W=R^TR$ for the signed basis R. The [second evaluation](interval_audit.py) lifts those same vectors to all 48,400 configurations and directly squares the rational residuals using the independently built hopping matrix. Both calculations give [identical rational intervals](refined.csv) for the differences $E_0-E_6$ and $E_6+11.2$. Each interval is strictly negative at the lower endpoint and strictly positive at the upper endpoint. Only the signs of these exact intervals establish the final digits. Each enclosing pair has width $10^{-14}$.

## Replay

From this folder with the [sibling small-cell study](../hubbard-shell-sectors/), NumPy, SciPy, OpenMP and a compiler with signed 128-bit integers. Use a clean copy with Python assertions enabled. The large Gram factors are regenerated. The small negative and residual witnesses are archived. No sampling or leaderboard verifier is involved.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3
g++ -O3 -march=native -fopenmp -shared -fPIC -std=c++17 integer_gram.cpp -o integer_gram.so
python3 independent.py
python3 interval.py
python3 refine.py
python3 interval_audit.py
~~~

The [first 48 tests](independent.log), [35 additional tests](interval.log), [last exclusion and rational signs](refine.log) and [full-space checks](interval-audit.log) record the run. Use [interval_trial.py](interval_trial.py) or the optional generate flag in [refine.py](refine.py) in a separate copy to regenerate trial coordinates. The replay above keeps archived coordinates fixed. This is an independently checked calculation within this study. It has not received external review.

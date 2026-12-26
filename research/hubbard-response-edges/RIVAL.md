# An exact eigenstate can lose the Hubbard comparison

**Counterexample.** Periodic 4×3, six electrons, nearest hopping 1, diagonal hopping p = −7/20 and U = 6. The all-spin three-hop search selects spin 3 at total energy **−11.4**. Its residual is exactly zero in exact arithmetic. A separate integer spin-2 trial has Rayleigh quotient **−11.4048292439248**. Therefore the error of the zero-residual selection is at least **0.00040243699 per site**. This is a one-sided statement. The [subsequent full-space calculation](SATURATION.md) proves spin 2 wins here and locates both crossings. The witness below remains a short independent test of the selection error.

[Witness](spin2_035.txt) · [Exact check](rival.py) · [Depths and arithmetic](rival.log) · [Numerical controls](BLOCKS.md)

## Why the comparison is exact

For −1/2 ≤ p ≤ 0 the six lowest one-electron levels have energies −4−4p, −2 twice, −1+2p twice and 4p. The other levels are 1 four times and 3−2p twice. This follows by substituting the periodic wave numbers into −2(cos kx + cos ky) − 4p cos kx cos ky. Six parallel spins have no double occupancy. The minimum spin-3 energy is therefore −10+4p, and spin lowering produces a balanced eigenvector with that same energy.

The witness has five up and one down electron, so its spin projection is 2. Basis order is lexicographic five-site combinations, then down site 0 through 11. The site index is x + 4y. The checker verifies all 924 components of spin raising vanish using exact integers. This proves spin 2. Applying spin lowering twice puts the trial in the balanced sector with the same Rayleigh quotient.

For the stored vector the squared norm N and the three integer quadratic forms for unit nearest hopping, unit diagonal hopping and double occupancy are

| N | A | B | D |
|---:|---:|---:|---:|
| 359999972116449480 | −4476794675154239952 | −592996182652990080 | 27251300236649184 |

Each move uses the permutation sign from occupied sites strictly between its endpoints for that spin. The trial quotient is (A + pB + UD)/N. This gives a reusable **exclusion region** in the interval above. Full polarization cannot be a ground state for

$$
U < [(-10+4p)N-A-pB]/D .
$$

At p = −7/20 the right side is exactly 2295087904141241 / 378490281064572, about **6.0637961368**. This is a sufficient inequality. It says nothing about which state wins above the line.

## How to catch it

After three hops the spin-2 trial is at −11.38999540. A fourth hop takes it to −11.40400076, below the exact spin-3 energy. The sixth reaches −11.40482924. The reference diagonalization gave −11.4048294094. Rounding the sixth-depth vector and applying 6I − S⁻S⁺ removes any spin-3 contamination. The checker reconstructs hopping directly from the site coordinates with arbitrary-precision integers. It uses neither SciPy nor the reference solver. Run `python3 rival.py`. To regenerate the witness in a clean copy use `python3 rival.py --generate`. Different floating-point environments can produce different valid witnesses.

On this case, both held-out [error fits](block_forecast.csv) predict zero for the winning eigenstate alone. When applied also to the competitors, both point to spin 2. Spending the next hop on that challenger resolves the mistake. No general stopping rule follows from a small residual in one symmetry sector.

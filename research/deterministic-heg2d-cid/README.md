# Deterministic continuum CID for eight pending HEG2D first-state rows

These are the eight finite high-density square periodic Gamma, equal-spin electron-gas rows of QMBL upstream [PR #86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) (Devin plane-wave Hartree-Fock first-state candidates, open and not independently officially scored). This does not claim an accepted leaderboard record or exact ground-state answer. It provides stronger deterministic upper bounds on the respective finite-system ground energies. Do not replace or close the existing owner's PR; these are independent deterministic method results.

| Instance | PR #86 trial estimate ± SE (Ha/e) | Rigorous trial Rayleigh interval (Ha/e) | Upper endpoint below #86 central estimate |
|---|---:|---:|---:|
| HEG2D/square_18_P_9_9_0.1 | 40.26911033725733 ± 0.012433 | [40.1747994860,40.1747994861] | 0.0943108512 |
| HEG2D/square_18_P_9_9_0.5 | 0.6070839256085638 ± 0.002487 | [0.5351232740,0.5351232741] | 0.0719606515 |
| HEG2D/square_18_P_9_9_1 | -0.16187917106087293 ± 0.001243 | [-0.2164965299,-0.2164965298] | 0.0546173587 |
| HEG2D/square_18_P_9_9_2 | -0.19729486899672513 ± 0.000622 | [-0.2333329252,-0.2333329251] | 0.0360380561 |
| HEG2D/square_26_P_13_13_0.1 | 45.98376932802192 ± 0.011852 | [45.8616821232,45.8616821233] | 0.1220872047 |
| HEG2D/square_26_P_13_13_0.5 | 0.8687449377451952 ± 0.002370 | [0.7899890237,0.7899890238] | 0.0787559139 |
| HEG2D/square_42_P_21_21_0.1 | 42.30166172124395 | [42.2468862912,42.2468862913] | 0.0547754300 |
| HEG2D/square_42_P_21_21_0.5 | 0.7096457068208221 | [0.6684863830,0.6684863831] | 0.0411593237 |

PR #86 reports two independent official-code 65,536-sample runs per row by its author, still awaiting maintainer remeasurement. The upstream variational bar was empty when #86 was written. The last two SEs are recorded in the user's research-index/data/progress.csv (0.0086132 and 0.0017226); the PR body points to logs. We do not assert statistical non-regression against a true unknown ground energy. The deterministic trial expectation (upper endpoint) is itself mathematically certified.

## Hamiltonian and basis

For N electrons at r_s, square cell side L=sqrt(pi*N)*r_s, area A=L². Electrons move in two dimensions with 3D pair interaction 1/r (not logarithmic 2D electrostatics) and neutralizing background. Use normalized plane waves at k=2*pi*m/L, m integral 2-vector. Fixed spin sectors N/2 + N/2, Gamma twist. Orbital set includes |m|²<=C; Fermi reference closed shell occupies N/2 smallest momentum norms per spin. Basis: reference and all double excitations preserving each spin count and summed momentum and with both inserted orbitals initially empty. A single excitation preserving all these quantities is impossible. All matrix elements within selected determinant space are retained, not merely interactions with the reference determinant.

| N | C=maximum integer momentum squared | spatial orbitals | spin orbitals | determinants |
|---:|---:|---:|---:|---:|
| 18 | 12 | 37 | 74 | 1,701 |
| 26 | 16 | 49 | 98 | 4,101 |
| 42 | 16 | 49 | 98 | 5,269 |

The reciprocal Coulomb kernel 2*pi/|k| divided by A gives 1/(L sqrt(s)) for s=integer squared momentum transfer. The many-body Hamiltonian inside finite subspace is

    H = (2*pi²/L²) T + (1/L) V + (N*xi_square/(2L)) I,

with diagonal T_d = sum_occupied |m_i|², V_{dd}=-sum_{i<j same spin} 1/sqrt(|m_i-m_j|²). The rigid background excludes q=0. For ordered pairs a<b and i<j with equal summed momentum and spin count, the antisymmetrized V transition equals the direct contribution delta_spin(a,i)delta_spin(b,j)/sqrt(|m_a-m_i|²) minus the exchange contribution delta_spin(a,j)delta_spin(b,i)/sqrt(|m_a-m_j|²), omitting q=0. Fermion signs follow c†_a c†_b c_j c_i: annihilate i then j, insert b then a, multiplying parity of preceding occupied spin orbitals. The exact contraction sorts pairs and counts both Hermitian entries.

Official contour/Ewald formula is documented at [verifier continuum.py constants](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L128-L192), [potential energy](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L194-L221), and [HF energy](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L325-L339). Our independently evaluated HF values match the exact reference table in [research index formula](https://github.com/jjoshua2/open-problems/blob/research-index/library/formulas/plane-wave-hartree-fock-energy.md) for all eight rows to printed precision, e.g. N18,r_s=.1 40.26352107503123 vs 40.263521. No fitted normalization.

## Floating-point search vs rigorous result

The search is deterministic on a fixed-seed eigensolver; see `ritz_observed.log` recorded from the run. Reproduce with commands:
 
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cid2d.py 12 2 18 --no-save
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cid2d.py 16 2 26 --no-save
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cid2d.py 16 2 42 --no-save

SciPy ARPACK computes the smallest Ritz eigenpair, with reported residual norms per particle. This guides the trial choice and independently measures numerical convergence but does not prove a lower bound to its eigenvalue. The proof only requires the finite represented state. Actual eigenvector amplitudes from the seeded run were rounded to integers on scale 10^12; they are stored exactly as compact gzip JSON. No optimizer, random search, matrix diagonalization, or floating point is required for the rational certificate:

    python certify2d.py            # all 8 rows
    python certify2d.py 18 26      # optional subset of particle counts
    python certify2d.py 42

The certificate reconstructs all orbital/determinant ordering, confirms each spin count/momentum and basis dimension, then exact integers accumulate norm, T, and grouped V numerator for each squared transfer s. It encloses 1/sqrt(s) by exact integer square-root floor and upper increment. Exact Fraction interval arithmetic combines kinetic and Coulomb terms and rounds outward to rational multiples 1e-10. The printed interval is a rigorous enclosure of the rational trial energy and is not a lower bound to any eigenvalue. Its upper endpoint is a proved variational upper bound, by Rayleigh-Ritz, for the finite full continuum ground state.

## Exact square Ewald Madelung enclosure

At unit length/area and Ewald splitting alpha=sqrt(pi), the real-space sum and reciprocal-space sum each have terms erfc(sqrt(pi)|m|)/|m|. The two subtraction constants are respectively 2alpha/sqrt(pi)=2 and 2sqrt(pi)/alpha=2 (same convention as verifier). Therefore

    xi_square = -4 + 2 sum_{m in Z², m!=0} erfc(sqrt(pi)|m|)/|m|.

Use all m in [-2,2]² except 0. Mills bound erfc(sqrt(pi)|m|)/|m| <= exp(-pi|m|²)/(pi|m|²) bounds omitted terms. Since excluded |m|² >= 9, drop denominator |m|² to overestimate. By union bound over coordinates, sum exp(-pi|m|²) over excluded points <= 2*[2exp(-9pi)/(1-exp(-7pi))]*(1+2exp(-pi)/(1-exp(-3pi))). Evaluate all factors as intervals by rational Taylor bounds and exact integer square-root brackets. Pi is independently bracketed via Machin identity and alternating arctan series. erfc is obtained from alternating erf series evaluated beyond the decreasing-tail threshold with explicit first omitted remainder. This independently computed unit square xi enclosure is approximately [-3.9002649200021136,-3.9002649200006596]. It agrees with the official verifier convention. No statistical error is used.

## Scope and limitations

The same cutoff produced N26 rs1 -0.14013925714 and N42 rs1 -0.15792142189 Ha/e, substantially above patunz listed variational energies of -0.19607442 and -0.23061042. We make no claims for those. The method excels over uncorrelated high-density HF and supplies independent deterministic checks; a truncated doubles ansatz is not size extensive and should not be extrapolated as a rigorous thermodynamic bound.

## Direct verifier HF normalization replay

`official_hf_check.log` records all eight official verifier `hf_energy(make_cell(2,"square",N//2,N//2,rs))` evaluations from upstream revision 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be; they all report closed shells. Comparison with ritz_observed.log gives agreement at floating-point roundoff (max difference below 5e-14 Ha/e). The independent exact Madelung calculation is used in the certificate itself.

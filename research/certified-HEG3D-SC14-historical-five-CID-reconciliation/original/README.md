# Deterministic plane-wave configuration interaction doubles for finite 3D electron gas

Research targets: `HEG3D/sc_14_P_7_7_0.1`, `0.2`, `0.3`, `0.4`, and `0.6` (same prefix), closed-shell periodic Gamma simple cubic, fixed spin populations 7+7, zero total momentum. QMBL research-index/data/progress.csv lists patunz variational values 106.92948866±0.002609573 and 25.41102697±0.0006915331 Ha/e respectively; no exact energy is claimed here. This is a deterministic variational upper bound in a finite continuum subspace, not an exact ground-state result nor a Monte Carlo estimate.

## Hamiltonian and finite basis

For N=14, cell side L=(4*pi*N/3)^(1/3)*r_s. A one-electron orbital is a normalized plane wave of momentum k=2*pi*m/L, m an integer vector, with spin either up or down. Final cutoff C=12 includes every vector |m|^2<=12, i.e. 179 spatial and 358 spin orbitals. Earlier C=9 included 123 spatial and 246 spin orbitals. Hartree-Fock reference determinant occupies 7 lowest orbitals per spin, corresponding to 0 and the six unit-axis vectors. Basis contains the reference and all distinct double excitations i,j -> a,b preserving total integer-vector momentum and both spin populations, with both inserted orbitals initially unoccupied. The result is 8645 determinants (5421 at C=9). Single excitations from reference preserving total momentum and spin are impossible. Higher-than-double excitations are excluded; all Hamiltonian matrix elements *inside* this selected subspace are retained.

With m dimensionless integer momenta, kinetic T_{ii}=sum_{occupied}|m_i|^2 and Coulomb V are separate rational matrices; the finite Hamiltonian is

    H = (2*pi^2/L^2) T + (1/(pi*L)) V + N*xi/(2*L) 1,

where xi=-2.83729747948... is the unit cubic Ewald Madelung self constant. The rigid background cancels the q=0 term. This is the same periodic Ewald convention used by QMBL, not an extrapolation to infinity.

For determinant diagonal, V_{dd} = -sum_{i<j, same spin} 1/|m_i-m_j|². For sorted distinct orbital pairs a<b, i<j preserving summed momentum and spin count, the antisymmetrized pair matrix element in dimensionless units equals

    <ab||ij> = delta_spin(a,i)delta_spin(b,j)/|m_a-m_i|²
             - delta_spin(a,j)delta_spin(b,i)/|m_a-m_j|²,

where terms with zero momentum transfer are omitted. Fermion action is c†_a c†_b c_j c_i: annihilate i then j and create b then a, each sign determined by the parity of preceding occupied orbitals in fixed spin-orbital order. Sum only distinct input and output determinants in the selected basis, counting their conjugate entries in exact contractions.

As independent checks:
- `independent/audit_signs.py` separately compared direct unsymmetrized second-quantized Coulomb action with the sorted-pair formula on all 729 matrix elements among 27 determinants of a smaller 2+2 zero-momentum test, exact agreement.
- Official verifier `hf_energy` on N=14, r_s=.1 yields 106.94750138613232 Ha/e; this code's reference HF is 106.9475013861323 Ha/e. Official components kinetic112.09128677543461, exchange−1.4923020092833217, xi=-7.3029667600379575 Ha (cell-scaled). Thus finite geometry and normalization match.

## Optimization vs certificate

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cid.py 12 3 --no-save` builds the sparse matrix and computes the smallest Ritz eigenpair with SciPy ARPACK, then optionally saves trial coefficients for densities. It uses a seeded initial vector for deterministic replay; omit --no-save to save NPZ candidate amplitudes. ARPACK serves only to find good trial vectors and supplies an approximate lowest-subspace-energy estimate. A rigorous claim does not depend on trusting the numerical eigensolver. The real coefficients of each candidate are rounded to integer amplitudes on scale 10^12 (the common scale cancels normalization); The final compressed JSON file cut12_coefficients.json.gz stores only exact integer coefficients and cutoff. The deterministic basis ordering is reconstructed in code (plane waves sorted by norm then lexicographically; reference first then ascending integer determinant bitset).

`python certify_batch.py` reconstructs each diagonal/transition directly from the input basis. It checks every represented determinant's spin populations and zero momentum, unique determinant IDs, and nonzero coefficient norm. Integer accumulators compute the exact kinetic factor and all Coulomb contributions grouped by integer transfer norm squared. It then computes their rational normalized expectations T,V. All integer and Fraction operations are exact.

Pi is rationally bracketed using Machin's identity and alternating arctan series; the cube root for L is enclosed using integer bisection. For unit periodic cubic Ewald with alpha=sqrt(pi),

    xi=-3 + sum_{m!=0} [erfc(sqrt(pi)|m|)/|m| + exp(-pi |m|²)/(pi |m|²)].

Both finite sums use all m in [-2,2]^3 except zero. Their terms are rigorously evaluated using exact alternating erf series (explicit first omitted term, in its decreasing alternating tail), positive-series exponential with geometric tail, integer-floor square roots, and exact rational interval operations. For excluded m, Mills inequality bounds erfc(sqrt(pi)|m|)/|m| <= exp(-pi|m|²)/(pi|m|²). Union-bounding the excluded cube by its three coordinate directions gives sum exp(-pi |m|²) <= 3*[2 exp(-9*pi)/(1-exp(-7*pi))]*(1+2 exp(-pi)/(1-exp(-3*pi)))². This yields the analytic upper bound on omitted contributions. The independently computed xi interval is roughly [-2.8372974794808763,-2.837297479478507].

Combine all arithmetic enclosures and round outward to multiples of 10^-10. The printed Rayleigh interval encloses the energy of the *represented rational trial state* in the full finite-cell continuum Hamiltonian. Its upper endpoint is therefore a proved upper bound on the true finite-cell ground energy, independent of statistical sampling and independent of whether the approximate eigensolve reaches the exact lowest eigenvalue of the restricted matrix. The interval is not claimed as a lower bound on either the lowest restricted eigenvalue or the true ground energy.

## Final results (cutoff 12)

| Instance r_s | Listed variational mean ± SE | Certified trial interval (Ha/e) | Difference below listed central value | Listed SE units |
|---:|---:|---:|---:|---:|
| .1 | 106.92948866 ± 0.002609573 | [106.9014666393, 106.9014666394] | 0.0280220206 | 10.74 |
| .2 | 25.41102697 ± 0.0006915331 | [25.4064345743, 25.4064345744] | 0.0045923956 | 6.64 |
| .3 | 10.69814504 ± 0.0003394357 | [10.6970323109, 10.6970323110] | 0.0011127290 | 3.28 |
| .4 | 5.68202367 ± 0.0013035871 | [5.6783055143, 5.6783055144] | 0.0037181556 | 2.85 |
| .6 | 2.21813027 ± 0.0001615682 | [2.2177667944, 2.2177667945] | 0.0003634755 | 2.25 |

The listed estimates are from research-index/data/progress.csv; comparisons in reported SE units do not establish rigorous bounds on these estimates or official leaderboard acceptance. Deterministic upper endpoints are the rounded-outward bounds; never report these as exact ground-state answers. This certificate is for finite cell, not thermodynamic limit.

No gain demonstrated at .5 or .7 through 1 in this cutoff-12 CID basis (see deterministic Ritz replay log). Since correlation energy in truncated CID is not size-extensive, these results do not imply infinite-system improvements. This method is useful for high density small cells and as a sampler-independent reference, especially before applying more expensive backflow/Jastrow trial families.

## Earlier cutoff 9 experiments

At r_s=0.1 for cutoff 9, the rational trial Rayleigh interval is [106.9024191031, 106.9024191032] Ha/e, below listed central value by 0.0270695568 Ha/e (10.37 of its reported standard errors; this comparison is not an error bound on the listed estimate).
At r_s=0.2 for cutoff 9, exact rational trial energy is [25.4073478420,25.4073478421] Ha/e. This is 0.0036791279 below listed variational central value (5.32 reported standard errors). Both certificate runs are independent of the float eigensolver; use the archived integer trial inputs.

## Fixed-seed eigensolver reproduction

The fresh seeded ARPACK run in ritz_cut12.log reproduced the ten density Ritz energies, with residual norms per electron of 3.77e-10, 5.17e-10, 6.37e-10, 8.78e-10, and 2.01e-12 Ha/e respectively for the five winning rows (.1,.2,.3,.4,.6). This confirms numerical convergence but is not used as a lower spectral bound. The exact rational contraction is the independent certificate.

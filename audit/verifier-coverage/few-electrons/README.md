# Rows with one or two valence electrons, without sampling

Energies in hartree. One electron: radial equation, convergence of displayed digits observed numerically. Two electrons: partial waves in B-splines (`two.py`), empirically extrapolated,
about 1e-5 estimated numerical precision, not a rigorous enclosure. The listed values are neural-network VMC estimates. An exact Rayleigh quotient is an upper bound; neither stochastic central values nor this finite-quadrature extrapolation are automatically certified endpoints.

| Row | This work | Listed |
|---|---:|---:|
| `Atom/Li_q0_s1_none_bfd` | -0.1963259 | -0.19631 |
| `Atom/Li_q0_s1_none_ccecp` | -0.1968528 | -0.196844(2) |
| `Atom/Li_q0_s1_none_stu` | -0.1960367 | -0.19602 |
| `Atom/Li_q0_s1_none_ecepp` | -0.1978503 | -0.19783 |
| `Atom/Li_q0_s1_none_eceppnocpp` | -0.1958638 | -0.19585 |
| `Atom/Na_q0_s1_none_bfd` | -0.1821439 | -0.1821 |
| `Atom/Na_q0_s1_none_ccecp` | -0.1862061 | -0.18618 |
| `Atom/Na_q0_s1_none_stu` | -0.1821270 | -0.1821 |
| `Atom/He_q0_s0_none` | -2.90372 | -2.90372(1) |
| `Atom/Be_q0_s0_none_bfd` | -1.01019 | -1.00969 |
| `Atom/Be_q0_s0_none_ccecp` | -1.01017 | -1.01011 |
| `Atom/Be_q0_s0_none_stu` | -1.01099 | -1.01095 |
| `Atom/Be_q0_s0_none_eceppnocpp` | -1.00771 | -1.0077 |
| `Atom/Be_q0_s0_none_ecepp` | **-1.01206** | **-1.01315** |
| `Atom/Mg_q0_s0_none_bfd` | -0.81981 | -0.81974 |
| `Atom/Mg_q0_s0_none_ccecp` | -0.82349 | -0.82346 |
| `Atom/Mg_q0_s0_none_stu` | -0.82074 | -0.82068 |

**Possible operator-convention mismatch.** The full-field CPP includes electron-pair cross terms. The exploratory extrapolation with that term gives -1.01206; excluding it gives -1.01317, close to the listed -1.01315. Wang et al. Eq. 11 displays a radial one-body CPP; Trail and Needs Eq. 3–4 describe a many-body CPP, with the radial expression restricted to one valence electron. The unpublished runtime implementation is not independently verified. The discrepancy is not a certified ground-energy exclusion: the current rigorous common lower -1.381509762397004 Ha cannot rule out the listed number. The NIST ionisation sum is for a different all-electron Hamiltonian. Thirteen CPP-on labels warrant a convention check, not a conclusion that thirteen energies are wrong. See [independent evidence-gap audit](ecepp-convention-review.md). The numerical table is unchanged.

**The other rows, by means in a Hartree-Fock determinant** (`polarization.py`, aug-cc-pVTZ, exploratory like the numbers above). The first column is the
listed energy with core polarization minus the one without, the others the mean of each form of the term, in millihartree. A mean leaves out
relaxation and correlation, about 0.3 to 1.2 millihartree here. In all 12 rows with three or more electrons or a hydrogen nucleus the listed change is
near the one-body form, which is also the form that Wang et al. display.

| Row | Listed change | One-body form | Whole term |
|---|---:|---:|---:|
| Li (one electron) | -1.98 | -2.03 | -2.03 |
| Be | -5.45 | -5.16 | -5.16 |
| B | -9.87 | -9.47 | -8.28 |
| C | -14.42 | -13.83 | -11.24 |
| N | -20.32 | -19.65 | -15.39 |
| O | -15.33 | -14.98 | -10.73 |
| F | -15.92 | -15.53 | -10.59 |
| LiH | -4.21 | -4.37 | -3.26 |
| BeH2 | -9.07 | -8.59 | -5.90 |
| BH3 | -13.88 | -13.02 | -9.41 |
| CH4 | -18.50 | -17.31 | -12.75 |
| NH3 | -22.63 | -21.53 | -16.43 |
| H2O | -16.58 | -15.90 | -11.24 |
| HF | -16.49 | -15.94 | -10.83 |

**Full pairs of the research verifier on the exact one-electron states**, 1,048,576 samples each, commit 73fff92. All eight pass, and the two scores
agree to 3e-9 hartree. They are candidates for when a verifier of QMBL covers these rows.

| Row | Seeds | Pair | Radial equation |
|---|---|---:|---:|
| `Atom/Li_q0_s1_none_bfd` | 4269398546, 1723923768 | -0.1963259199 | -0.1963259199 |
| `Atom/Li_q0_s1_none_ccecp` | 967771887, 3723680106 | -0.1968528405 | -0.1968528405 |
| `Atom/Li_q0_s1_none_ecepp` | 1653856927, 2302701124 | -0.1978502645 | -0.1978502645 |
| `Atom/Li_q0_s1_none_eceppnocpp` | 120832258, 1724336895 | -0.1958637726 | -0.1958637726 |
| `Atom/Li_q0_s1_none_stu` | 2865411214, 3816026094 | -0.1960367010 | -0.1960367010 |
| `Atom/Na_q0_s1_none_bfd` | 618512945, 3210035840 | -0.1821439408 | -0.1821439408 |
| `Atom/Na_q0_s1_none_ccecp` | 1696977022, 2936296321 | -0.1862061256 | -0.1862061256 |
| `Atom/Na_q0_s1_none_stu` | 2479889976, 3990222581 | -0.1821270440 | -0.1821270440 |

**A correlated state.** The partial waves up to l = 4 of beryllium with eCEPP and core polarization, energy -1.0120132, pass a full pair: seeds
3054007242 and 2488262896, -1.01196183 ± 0.000047 and -1.01202725 ± 0.000041, mean -1.0119989 ± 0.0000310. This tests the part of the core polarization that
couples the electrons.

Scripts: `two.py L m rows...`, `make.py row` with `state_one.py`, and `make_two.py row L m` with `state_two.py` for the verifier.

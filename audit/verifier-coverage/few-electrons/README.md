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

Scripts: `two.py L m rows...`, `make.py row` with `state_one.py`, and `make_two.py row L m` with `state_two.py` for the verifier.

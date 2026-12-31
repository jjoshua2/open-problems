# Rows with one or two valence electrons, without sampling

Energies in hartree. One electron: radial equation, all digits shown are converged. Two electrons: partial waves in B-splines (`two.py`), extrapolated,
about 1e-5. The listed values are neural-network VMC, upper bounds, so the exact energy must be just below them.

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

**The one that does not fit.** With core polarization, the term `-alpha |F|^2 / 2` couples the electrons in pairs. Without that part the program gives
-1.01317, the listed value. So the source seems to have used the one-electron part only. The measured ionisation energies of beryllium add up to
1.01185 hartree (NIST), close to the full term. This concerns the 13 `_ecepp` rows with more than one electron: their listed energies belong to
another Hamiltonian than the potential's authors define, or the rows should say so. Nothing was changed anywhere.

Scripts: `two.py L m rows...`, `make.py row` with `state_one.py`, and `make_two.py row L m` with `state_two.py` for the verifier.

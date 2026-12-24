# Atoms in the STO-3G basis

In this basis an atom from Be to Ne has five orbitals, so the full matrix has at most 100 determinants. Integrals over the
Gaussians have closed forms. They are evaluated in interval arithmetic from the decimal exponents and
coefficients that PySCF uses. The upper bound is the energy of a fixed trial vector. The lower bound comes from exact
elimination of (matrix - bound): positive pivots show that no eigenvalue lies below it.

The sector is the largest S^z of the listed spin. The numbers agree with PySCF's full CI, which was used only as a check.

`python3 atoms.py` (needs mpmath and numpy)

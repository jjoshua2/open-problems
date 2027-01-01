# Coulomb triples from a fixed free determinant

## Decision

Two hypotheses failed. The [trained comparisons](../../triples-residual/README.md) motivated the first question. Is a three-electron correction generically larger in 3D relative to the pair scale? In this weak-coupling diagnostic the opposite ordering holds for every proposed shell pair at both cutoffs. In the first six systems an exploratory division by the doubles norm squared per electron reverses that result. We then [froze both directions and a one-miss rejection rule](https://github.com/jjoshua2/open-problems/blob/4a2296f9eaef86332be23118943caef76b71d733/claims/X-gas-triples-shells.md) before running four new systems.

| N in 2D / 3D | Cutoff | R in 2D | R in 3D | Adjusted 2D | Adjusted 3D | Joint prediction |
|---|---:|---:|---:|---:|---:|---|
| 50 / 66 | 2 | .3825 | .1891 | 5.293 | 7.074 | passes |
| 50 / 66 | 2.5 | .3860 | .1938 | 5.113 | 7.154 | passes |
| 114 / 114 | 2 | .7819 | .4258 | 7.772 | 7.443 | **fails** |
| 114 / 114 | 2.5 | .7501 | .4274 | 7.220 | 7.430 | passes |

All ratios here use $r_s=1$. The same-size comparison isolates a cutoff sensitivity in the adjusted ordering. Neither dimension by itself nor that normalization explains the previous trained fits. The [paired table](pairs.csv) identifies the original and held-out panels. Cutoffs on the same cell are correlated. This is a deterministic calculation, with no count of independent statistical trials.

## Definition and scope

Take a closed unpolarized shell on an untwisted square or simple cubic cell. Use the noninteracting spectrum $k^2/2$, continuum Fermi momentum $k_F$, and all orbitals through $k_{\max}/k_F$ equal to 2 or 2.5. Densities are $1/(\pi r_s^2)$ or $3/(4\pi r_s^3)$. Subtract zero momentum. The antisymmetrized matrix element $v_{ab,ij}$ uses $2\pi/(A|q|)$ in the plane or $4\pi/(V|q|^2)$ in space and the spin Kronecker factors. For occupied $i,j,k,m$, virtual $a,b,c,e$ and positive free energy differences $\Delta$, define

$$
 t_{ij}^{ab}=-v_{ab,ij}/\Delta_{ij}^{ab},\qquad
 W_{ijk}^{abc}=\sum_{\rm cyclic\ in\ each\ triple}
 \left[\sum_e v_{bc,ek}t_{ij}^{ae}-\sum_m v_{mc,jk}t_{im}^{ab}\right].
$$

Momentum and spin leave at most one intermediate per sum. Over distinct excited determinants, take positive magnitudes per electron $B=\sum|v|^2/(N\Delta_2)$ and $T=\sum|W|^2/(N\Delta_3)$, ratio $R=T/B$, and adjusted ratio $R/(\sum|t|^2/N)$. $T$ is the magnitude of the isolated fourth-order path through triples. Other fourth-order terms, screening, orbital relaxation and optimized-state residuals are outside this test. A large ratio warns against treating low-order terms as accurate energies.

The [original data](direct.txt) and [new data](holdout.txt) give dimension, N, cutoff, spin-orbitals, allowed doubles and triples counts, B, particle-only and hole-only squares and combined T (all gap weighted per electron in Hartree), R, squared doubles and triples amplitudes per electron and CPU seconds. The original [derived panel](summary.csv) includes cancellation $1-T/(T_P+T_H)$. Scaling the same shells to $r_s=2$ multiplies the interaction by 1/2 and free gaps by 1/4. Thus B stays fixed, T and R quadruple, and squared norms scale by 4 and 16. These are analytic rescalings only.

## Replay

    g++ -O3 -std=c++17 shell.cpp -o /tmp/shell
    for c in 2 2.5; do for s in '2 18' '3 14' '2 26' '3 38' '2 42' '3 54'; do /tmp/shell $s $c; done; done > direct.txt
    python check.py
    g++ -O3 -std=c++17 holdout.cpp -o /tmp/gas-large
    for c in 2 2.5; do for s in '2 50' '3 66' '2 114' '3 114'; do /tmp/gas-large $s $c; done; done > holdout.txt
    (cd .. && python summarize.py)

The [first range guard failure](attempt.txt) prompted a wider enumeration and full rerun. The [direct Fock calculation](check.py) on both smallest systems at cutoff 2 enumerates fermionic signs without the point-group reduction. All four energy sums agree to 1e−10 relative. The frozen extension enlarges the orbital cube and guards only. The kernels are scoped to these shells. The next distinguishing experiment is a basis-converged comparison on matched **trained** parents after enlarging the pair space. No records, energies for submission or phase extrapolations follow from these diagnostics.

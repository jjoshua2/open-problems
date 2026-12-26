# Check the spin sector before spending more Lanczos steps

Research snapshot using [research-index at 5cb314b](https://github.com/jjoshua2/open-problems/tree/5cb314bb45378fcdd15167c1c5ba1659658428b5), dated 2026-12-25 in Maryland. The code and data were generated for this study. Nothing here is an official measurement, a large-cell record or an independently reviewed repository certificate.

## What changed

1. **A concrete repair of [E-131](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md).** In the periodic 3×3 Hubbard model with 2+2 electrons, the ground state switches once from spin 0 to spin 1 as U/t rises through 3.74269746901 to 3.74269746902. An even start cannot find the odd branch. At U/t = 8 a two-term odd start lowers the eight-step error from 0.02627081669 to 0.000000610403 per site. That is about 43,038 times smaller at equal depth. The old eight-step value is distinct from the even-sector floor of 0.004325844 per site. The run reconstructs the logged constant state with g = 2.25 from the rounded tracker results. The original executable was unavailable at the cited location. See [exact proof](PROOF.md), [integer sign checks](sector_certificate.json), [site replay](sector_replay.csv).
2. **An empirical warning sign and a remedy.** For a single spin-restricted determinant, a partially occupied tie at the free Fermi level flags large errors that variance misses. Retaining the whole partially filled shell in a small variational diagonalization let different symmetries compete. Among 36 held-out open-shell tests this removed a median 98.2% of the original two-step error at the same two steps. The shell basis contains 4 to 36 product determinants in these tests. The cost is higher.
3. **An overstated causal inference in [E-345](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/log/2026-12-24-X-spin-factor-ed-goodref-Devin.md).** Good signs can matter, but available amplitude improvements matter too. Multiplying the same U=2 state by a positive one-parameter weight leaves all signs and zeros intact. That intervention sharply reduces the extra benefit of a switched exponential. This tests sufficiency of the sign explanation, not necessity.
4. **A low-cost implementation to try.** [shell_amplitudes.py](shell_amplitudes.py) evaluates the entire coefficient table from one QR factorization for one active particle or one active hole per group. The [next experiment](NEXT.md) tests this on existing trained states. An active space selected from a free spectrum may be different from the one a trained determinant needs.

## What was tested

Energies use hopping magnitude t=1, $H=T+UD$, $D=\sum_i n_{i\uparrow}n_{i\downarrow}$. Each geometric link is counted once with both directions. A two-leg ladder has one rung per column. Boundary letters are x then y. O is open, P periodic and A antiperiodic. The optional diagonal hopping enters as minus t-prime, with boundary signs. Rows are balanced, with the same particle count per spin. The graph label is Lx × Ly, two boundary letters, count per spin and t-prime. Labels use x in place of ×.

* Development used 27 two-leg specifications. Held-out evaluation used 28 specifications on 3×3, 4×3 and 4×4. Each was run at U = 4, 8, 12. This gives 81 development and 84 test cases. The same geometries recur at different couplings. Counts are descriptive, not independent trials. See [design](DESIGN.md) and [cases](cases.py).
* Numerical references are full fixed-population Lanczos eigensolves over 784 to 245,025 configurations. [parity_recheck.py](parity_recheck.py) reconstructs hopping signs by inserting one site in an ordered list, splits spin-exchange parity and applies a matrix-free product Hamiltonian. The lower of the two minima agrees within 7.82e-14 total on all 165 cases. The largest residual in the parity check was under 1.18e-9. These are floating-point checks. No claim of completeness of a degenerate eigenspace is made from individual numerical eigenvectors. Only the specific [3×3 proof](PROOF.md) uses exact arithmetic to certify sector ordering.
* A single parent occupies the free lowest orbitals with the same choice for both spins. Inside degenerate sets, a fixed diagonal perturbation projected within each tied eigenspace resolves the choice. A single scalar g in $e^{-gD}$ is optimized for energy by bounded scalar search. Kk denotes the Ritz minimum in $\{p,Hp,\ldots,H^k p\}$. Orthonormalization uses two passes. The full-shell comparison holds g fixed at the single parent's value and spans every tied product, including different occupancies for up and down spins. The best-product control separately adjusts g for each discrete product in the chosen orbital basis. It is an extra retrospective control, not an optimization over continuous orbital rotations, other symmetry-breaking determinants or trained neural states.
* Tied-shell selection and the compressed tests were added after seeing ladder results. The single-parent path test and the full-shell recipe were specified before inspecting the held-out energies. The parity-preserving compression, best-product search, 3×3 exact analysis, and O-39 comparison are follow-ups. The [fit](fit.json) uses ladder labels only. All coefficients of Ritz combinations are solved on the target Hamiltonian without using its exact answer. This is transfer of a recipe, not zero-shot transfer of those coefficients.

## Which changes actually paid

Median error per site on the 36 held-out cases with tied occupied and empty levels, in units of t. Win counts require a total energy improvement greater than 1e-8.

| Method | Median error | Wins vs best individual product + six steps |
|---|---:|---:|
| Restricted choice, two Lanczos steps | 0.0503128 | 0 |
| Restricted choice, six steps | 0.0405738 | 0 |
| Best separate product, six steps | 0.00474481 | baseline |
| Full shell, two steps | 0.00093648 | 30 |
| Full shell, all T and D words to order two | 0.00076339 | 33 |
| Full shell, resolved two-hop paths | 0.00035488 | 34 |
| Full shell, four ordinary steps | 0.00008008 | 36 |
| Full shell, six ordinary steps | 0.00000553 | 36 |

The two-hop result loses to the best individual six-step run at 3×3 PO 4+4 U=4 and 4×3 PP 4+4 U=12. Against six steps from the original restricted choice it wins 35 of 36. Against four full-shell steps it wins just 2 of 36. The accuracy result alone says nothing about end-to-end runtime. Ordinary Lanczos at greater depth is often the best option in exact enumeration. Fewer hops can matter in variational Monte Carlo, where each added hop generates many configurations.

**What is irrecoverable from the original start.** An identical up/down determinant product times a symmetric weight is even under spin exchange. So are all its powers of H. Of 36 tied held-out cases, 15 have a strictly lower odd ground energy. In these 15 the parity obstruction alone accounts for a median 49.2% of the error after two ordinary steps. Across 48 closed-shell tests none had a lower odd state. In the ladder set the counts were 9 of 27 and 0 of 54. This is a warning flag for this sample, not a theorem that a tie implies odd spin. Even sectors also contain different momenta and spin values.

**Two-hop method.** Decompose $T=T_-+T_0+T_+$ by how much each hop changes D, output minus input. This is the standard Hubbard decomposition associated with the [t/U expansion](https://doi.org/10.1103/PhysRevB.37.9753). Inspired by the [t-J split method](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/library/formulas/hopping-exchange-krylov-basis.md), use the 18 candidate directions $I,D,D^2,T_a,DT_a,T_aT_b$ on the parent. Here $a,b$ range over −, 0, + and the rightmost operator acts first. Because $[D,T_a]=a T_a$, the reversed single-hop words add no directions. The comparison split2 uses the seven words $I,T,D,TT,TD,DT,DD$. Full paths contain split2, which contains K2. For a free eigenstate dressed by $e^{-gD}$, the relation $T_0p=E_{free}p-\sum_{a=\pm 1}e^{-ga}T_ap$ eliminates rightmost zero-change actions. [manifold.py](manifold.py) therefore needs only 13 of the 18 directions. Rank-revealing Gram whitening discards dependencies at a relative 1e-11 threshold, with small-column safeguards.

**Negative result.** Starting from one Slater product, resolved paths removed only 19.27% of the split2 residual at the median on all 84 test cases. This misses the planned 20% criterion. They beat K4 in just 2 cases. The median removal was 34.0% on closed shells but only 5.69% on tied ones. After restoring all tied products it was 47.38% on those same tied cases. A larger endpoint-conditioned basis barely cleared 20% overall. The four extra words selected on ladders (−+, 0−, −−, +0) recovered 18.31% on all tests. This puts the decision about the parent before the choice of terms.

**Compression.** Selecting a single best linear combination before correction matched the full two-hop result to 1e-7 total in 29 of 36. Keeping a separate combination for each exchange parity matched 33 of 36. It missed the 3×3 open 4+4 U=8 and 12 cells and 3×3 PO 4+4 at U=4. This was retrospective. At 3×3 PP 2+2 U=8, the even trial starts lower (−8.55113 vs −8.53662), but the corrected odd trial wins (−8.68919 vs −8.65260).

**Related archived control.** [O-39](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/log/2026-12-23-O-39-MUSE.md) reports a 0.04240 per-site starting gap with 97.3% removed by an optimized pair state plus two steps on periodic 3×3 4+4 U=8. Its implied remaining error is about 0.00114. Full-shell paths leave 0.000330 in this study. On periodic 4×3 5+5 U=8, a closed shell outside the 165-case study, paths give −0.892309 per site, better than O-39's Slater two-step −0.890455 but worse than its paired two-step −0.894466. The comparisons are against rounded log numbers. They do not establish an equal-cost advantage. See [comparison](o39_comparison.csv).

## Predicting the error and isolating the factor effect

Taking the error as $\delta=(E_{K2}-E_0)/N$, let $v=\mathrm{Var}_{K2}(H)/N$ and let I be one if the free orbital gap is below 1e-8 and zero otherwise. The simplest shell-aware log fit is

$$
\widehat\delta=0.1545353\ v^{0.9311744}\,\exp(1.4902797 I).
$$

Here v uses the variance of the actual Ritz vector and units t=1. A tie multiplies the prediction by 4.44 at fixed v in this fit. No exact energies enter the input features. On the 84 held-out cells, the fitted variance-only regression was within a factor two 43 times, the tie flag lifted this to 63 and also including the log of the gap floored at 0.1 gave 66. The corresponding mean absolute errors per site were 0.01735, 0.01294 and 0.01222. More features gave 63 and 0.01289. These estimates are diagnostics for this parent and method. They are unsuitable as energies, error bars or bounds for the leaderboard. This complements the [E-343 forecast study](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/log/2026-12-24-X-record-book-formulas-method-shares-CLAUDE.md), which used different reference labels and a different task.

The exact parent $\phi_2$ satisfies $H(U)\phi_2=[E_2+(U-2)D]\phi_2$. Where it is nonzero its centered local energy is exactly proportional to the centered double occupancy. An unswitched exponential of that local energy is just a Gutzwiller factor up to normalization. The [switched version](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/log/2026-12-23-X-lattice-energy-factor-Claude.md) has additional configuration dependence. We used the squared off-diagonal move sum, 1.5 times its weighted median, and optimized the isolated factor before adding it as one vector to K2. The [controls](controls.py) retain the linear term at exact zeros.

Reweighting the U=2 parent by positive optimized $e^{-gD}$ left its signs and zeros unchanged. The extra gain of the switched factor over K2 shrank on 75/84 held-out rows. Its median fell from 0.0002410 to 0.000001284 per site, or from 12.91% to 0.396% of the respective remaining errors by paired fraction medians. These are two sets of medians. They are not the median of ratios between runs. The intervention changes probabilities and the remaining error, so it rules out signs alone as a sufficient explanation. It does not isolate every cause. At degeneracies the reference is one reproducible numerical representative. U=2 controls are diagnostics only. A good reference at another interaction can even have the wrong symmetry, as in the 3×3 crossing.

## Reproduce

Use Python 3.12 with the packages in [requirements.txt](requirements.txt). All computations use CPU. Use a fresh extracted directory. Scripts use local files and do not access the network. From this directory run the exact result first.

~~~bash
python proof.py
python audit_fourier.py
python reproduce.py
python test_shell.py
python validate.py
~~~

The exact proof needs only NumPy and Python integers. To rebuild the numerical study and refit, run the following. The scripts create a work directory and reuse finished rows. Relax numerical comparison tolerances for alternative BLAS implementations or bases inside ties. The individual product control can depend on the eigensolver's basis.

~~~bash
python run.py train --jobs 2
python manifold.py train
python compress.py train
python learn.py
python run.py test --jobs 2
python manifold.py test
python compress.py test
python alternate.py
python parity_recheck.py --jobs 2
python collect.py
python compare_o39.py
python screen.py
python curve.py
python validate.py
~~~

[Data dictionary](DATA.md) describes the tables and evidence levels. Only the small-cell trial calculations and proofs were run here. The bundled research scorer is for frozen submission candidates. No such checkpoint or official result was created.

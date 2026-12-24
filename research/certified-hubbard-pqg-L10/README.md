# Exact finite Fourier extension to 10×10 Hubbard

This is a research lane for rationally certified lower bounds, not claimed variational upper energies or accepted QMBL records. Hamiltonian (H=-\sum_{\langle i,j\rangle,\sigma}(c_i^\dagger c_j+h.c.)+U\sum_i n_{i\uparrow}n_{i\downarrow}), square torus, t=1, 100 sites, 200 undirected nearest-neighbor bonds, Nup=Ndown=50. No energy shift. Official metadata pinned in official_metadata.json.

## Proven phase handling

Previous exact checker used only single square-root fields at sizes 4, 6, 8. The 10-period Fourier phase uses integer coefficients over 4 in real basis (1,a,b,c), with a=sqrt(5), b=sqrt(10-2a), c=sqrt(10+2a). The positive roots obey a²=5, b²=10−2a, c²=10+2a, ab=2c−b, ac=2b+c, bc=4a (squaring and positive signs identify each). Starting with (cos θ,sin θ)=((1+a)/4,b/4), exact symbolic arithmetic independently verifies all ten phase powers and order 10 in phase_control.py. The chosen power is exp(2πi/10): its real part >1/2 and imaginary part >0, first-quadrant primitive root. Independent adjacency-spectrum checks at L=4,6,8,10 provide floating calibration only.

Integer square roots enclose a by dyadics with denominator 2^50, then enclose b,c by interval substitution inside the radicands and outward integer square root. These intervals have scaled widths 1,2,1. All Fourier terms in the dual reconstruction are linear in single cos/sin phases (products reduce by integer exponent addition first), so no floating phase coefficients enter the exact evaluation. For a sum A0+Σ Ai*r_i, exact center numerator is A0*Z+Σ Ai*li, error numerator Σ |Ai|(hi-li), where Z=2^50. Residual loss uses absolute center plus this error, including after the exact weighted-median subtraction of any *rational* Pauli-class relation. Main term uses center minus uncertainty. The dyadic dual coefficients themselves are exact, checked for range; the approximate optimizer does not supply the bound. Exact integer Gram factors prove all positive-block losses by Frobenius residual bounds. Binary64 bincount is used only for integer terms with absolute partial sum bounded strictly below 2^53; otherwise use checked int64. No spectral accuracy of floating eigensolver is assumed.

## Scope and dependencies

This extension uses transparent moment enumeration and numerical solver from detochenko's LeftToSolve #346726 with source attribution and inherited Apache-2.0 license. Code archived at ../lts_hubbard_comp346726/run.py (SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12); exact evaluator independently reconstructs rational spin coefficients, operator coefficients and phase sums. Previously validated finite-system proof assumptions are in ../lts_hubbard_ext36_small/README.md and ../lts_hubbard_ext28_frozen/README.md. Python+NumPy+mpmath (source imports mpmath; exact evaluation uses Fraction and integer arithmetic). Numerical solve is not a certificate. Independent exact replay uses saved dual witness only. No thermodynamic or cross-size claims.

## Feasibility

Ext12 measured at L=10: 33354 momentum orbit variables plus 21 stars, 69170 local variables, 1357 equalities, local blocks 74,74,32,32; the dense link matrix is 328.944 MB. Model build 134.73 s; solver construction finished 142.94 s; RSS 1,802,700 KiB. Full ext36+PH would further increase cost, so the first actual controlled case used the minimal base onsite and nearest-neighbor operator set, not ext12 or ext36. This retains all PQG global blocks and the local original base moments, but no added extra operators. Actual minimal model 33375+2351 variables, 417 equalities, blocks 14,14,4,4; built in 15.0 seconds and solver ready in 15.94 seconds, RSS 400268 KiB.

## Replay

```sh
cd lts_hubbard_ext36_L10
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python phase_control.py
python build_probe.py ext12 build solver
python solve.py 10 2 50 minimal 800 L10_U2_minimal
python exact_finite.py 10 2 50 minimal L10_U2_minimal.npz L10_U2_minimal_exact.json
python exact_finite.py 4 2 8 ext36_ph ../lts_hubbard_ext36_small/L4_U2_2000.npz L4_regression.json
```

## Result of first actual 10×10 case

Hubbard/square_100_P_50_2 (QMBL source blob cd28fd28ece4d15842c5089a43e29beaeead2664), exact raw per-site lower:
`-120449655034993790290083547216707/99035203142830421991929937920000`,
outward rational `-1216231/1000000`, total `-1216231/10000`.
Prior strongest registry value (registry blob 38e75c599c2184a38fa6e4f7d2752611afb610a1 at pre-run review) was −1.38068/site. Gain +0.164449/site, approximately 77.7% of the former gap to published stochastic AFQMC −1.16908 ±0.00004/site. It remains a lower bound, not an estimate or an accepted score. No Monte Carlo or extrapolation.

The 800-step cold solve completed in 110.52 seconds, max RSS 476884 KiB. Only the independent exact replay is authoritative: 63.74 seconds, max RSS 307252 KiB, exit 0. (Exact numerical main −1.2130127774444759, PSD residual loss 0.0032178805909972856, coefficient residuals ≈4.8e−8 in total.) Generalized checker independently replayed the saved 4×4 U2 ext36+PH witness and reproduced the earlier raw exact Fraction identically in 7.01s, and exact phase algebra controls passed all L4/6/8/10. No claim on L10 U4/U6/U8 yet. The minimal operator variant has no phase-hole equality constraints; it is a genuine weaker-but-cheap relaxation with all global PQG blocks, valid on the identical finite torus.

The strongest next path is a same-geometry warm dual transfer to U4/U6/U8 with minimal operators first, then pad local blocks to ext12 and optimize a bounded number of steps. The existing proof does not transfer a solved finite score by analogy. The full ext12 probe was deliberately not optimized due to build overhead and CPU budget.

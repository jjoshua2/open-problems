# Deterministic selected doubles for finite 3D fcc54 HEG at r_s=2

Target HEG3D/fcc_54_P_27_27_2, 54 electrons, 27+27 spin populations, Gamma periodic, primitive fcc cell. The upstream [PR #90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) is an open, pending Hartree-Fock first-state candidate by Devin, 0.040913367272 Ha/e, with two independently seeded entrant-side verifier runs. Research-index/data/progress.csv records this as no listed variational bar and reported 0.0002121 error bar. Upstream search for fcc54 rs2 retrieved only #90. Other fcc102/178/226 first-state PRs are already upgraded to SJB; no weaker duplicated entries are proposed.

Our exact rational selected-determinant Rayleigh interval is

    [0.0265572579, 0.0265572580] Ha/e.

The upper endpoint is a rigorous deterministic variational upper bound on the true finite-cell ground energy, not an exact answer or an official score. It is 0.014356109272 Ha/e below PR #90's pending central estimate, not a claim of a new accepted record. The official exact uncorrelated HF normalization is 0.04061955177221851 Ha/e; the correlated state lowers this by >0.01406229 Ha/e.

## Primitive geometry and momentum basis

Use dimensionless primitive cell unit matrix A0 rows (0,1/2,1/2), (1/2,0,1/2), (1/2,1/2,0), volume 1/4. Cell scale L=(16*pi*N/3)^(1/3)*r_s. Physical real cell A=L*A0; physical reciprocal rows (2*pi/L)*B0 where B0=A0^{-T} with rows (-1,1,1), (1,-1,1), (1,1,-1). Its reciprocal lattice consists exactly of integer physical-coordinate vectors p whose three coordinates have the same parity: p=m*B0 for integer m, inverse m=( (p_y+p_z)/2, (p_x+p_z)/2, (p_x+p_y)/2 ).

Take all such p with |p|²<=24, yielding 137 spatial/274 spin orbitals. Order by (norm², px, py, pz), up spin block first, then down. Closed-shell reference (27 per spin) occupies norm shells 0,3,4,8. Generate unique reference double excitations |ij->ab> preserving total momentum and each spin population with both inserted orbitals initially empty. Rank by (direct-exchange antisymmetrized matrix element)^2 / kinetic integer gap, using the squared integer transfer Coulomb coefficients. This score is only a heuristic, not claimed as error control. Take the top 8000 candidates (ties sorted by determinant bitset), then sort chosen determinants by bitset and prepend reference. The frozen basis is explicitly supplied as exact occupied orbital IDs, not dependent on trusting floating-point ranking. Every candidate has zero summed momentum.

The Hamiltonian on this finite determinant basis is

    H = (2*pi²/L²) T + [4/(pi L)] V + N*xi0/(2L) I,

because A has volume L³/4. T is diagonal sum of |p|²; V diagonal is minus the sum of 1/|p_i-p_j|² over occupied same-spin unordered pairs. The off-diagonal dimensionless V between pairs i<j and a<b conserving spin/momentum is delta_spin(a,i)delta_spin(b,j)/|p_a-p_i|² minus delta_spin(a,j)delta_spin(b,i)/|p_a-p_j|², omitting zero transfer, with fermion sign from c†_a c†_b c_j c_i. This is full selected-subspace CI, not just a star Hamiltonian. Each selected basis interaction is retained. Earlier independent validation of the same pair formula against direct unsymmetrized second-quantized action on 729 smaller exact matrix entries passed.

The convention matches QMBL official [continuum.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be/qrec_verify/continuum.py). Direct HF check log shows identical primitive-cell normalization: ours 0.04061955177221857 vs official 0.04061955177221851 Ha/e, official xi=-0.23701845319854487 (cell-scaled).

## Numerical optimization/replay

    g++ -O3 -std=c++17 build_fcc.cpp -o build_fcc
    ./build_fcc 24 8000
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python ritz_fcc.py 24

This builds a 8001×8001 symmetric sparse matrix with 421,873 nonzeros and computes the smallest Ritz pair via seeded SciPy ARPACK. The residual norm per electron was 2.2255686859355396e-12 Ha/e. Energy 0.026557257982784382 Ha/e. A nested 3001-determinant run gave 0.03009214719443945 using 154873 nonzeros and residual 3.897385149890775e-12 Ha/e. Selected CI substantially improves the weak first state while remaining manageable on CPU, but is not size extensive. No extrapolation to infinite lattices is asserted.

## Rigorous arithmetic independent of the numerical eigensolver

Use frozen integer coefficients and occupied orbital ID lists:

    g++ -O3 -std=c++17 cert_fcc.cpp -o cert_fcc
    python - <<'PY'
    import gzip,json,shutil
    with gzip.open("det_basis.txt.gz","rb") as s, open("det_basis.txt","wb") as d:
        shutil.copyfileobj(s,d)
    j=json.load(gzip.open("coefficients.json.gz","rt"))
    open("coefficients.txt","w").write("\n".join(map(str,j["coeffs"]))+"\n")
    PY
    ./cert_fcc 24 det_basis.txt coefficients.txt > contraction.txt
    python cert_math_fcc.py contraction.txt

The exact evaluator checks orbital IDs, first HF determinant, no duplicate determinants, number of electrons and spin counts, total momentum zero, integer coefficient count and magnitude <=10^12. It reconstructs orbitals from parity and cutoff, exact norm Z, T numerator, and V grouped integer numerators by squared integer transfer. Signed 128-bit products are bounded: coefficient pair magnitude <=2*10^24; kinetic diagonal <=54*24*10^24; all additions overflow-checked with compiler builtin and assertion. The resulting exact normalized kinetic and Coulomb expectations are rational numbers. Exact contraction stdout and logs are included. The reported interval encloses this explicit rational trial energy and is not a lower bound to any eigenvalue. Its upper endpoint satisfies Rayleigh principle for the full finite-cell Hamiltonian.

## Rigorous primitive fcc Ewald constant

Work at unit A0, volume Omega0=1/4, Ewald splitting alpha=sqrt(2*pi). Let R=m*A0 and g=m*B0, m integer. In dimensionless units

    xi0 = -2*sqrt(2)-2 + sum_{m!=0} erfc(sqrt(2*pi)*|R|)/|R|
                           + (4/pi) sum_{m!=0} exp(-pi*|g|²/2)/|g|².

Here subtraction constants -2alpha/sqrt(pi)=-2sqrt(2) and -pi/(alpha² Omega0)=-2 include the usual rigid background. Sum all m in [-3,3]^3 except zero; group equal exact rational R² and integer g². All included terms are enclosed by exact rational interval arithmetic: pi via Machin identity and alternating arctan bounds; square roots via integer floor; exponentials by reciprocal positive Taylor bound; erfc via alternating erf with explicit omitted term (above decreasing-tail threshold) for moderate argument and Mills erfc(x)<=exp(-x²)/(sqrt(pi)*x) for large argument. For very large exponential arguments use monotonic upper exp(-40), lower 0. Each omitted tail is rigorously bounded: singular values of A0 at least 1/2 and B0 at least 1, so the omitted real and reciprocal terms are together <= (4/(pi sqrt(2))+4/pi)*exp(-pi |m|²/2) pointwise. The union bound of excluded cube (some coordinate abs>=4) gives

    sum_omitted exp(-pi |m|²/2)
      <= 3*[2 exp(-8pi)/(1-exp(-9pi/2))]*(1+2exp(-pi/2)/(1-exp(-3pi/2)))².

Thus independently computed primitive xi0 enclosure approximately [-4.584862074113802,-4.584862073794207], consistent with float and official cell normalization. Finally combine exact pi, square/cube-root L interval, exact rational T,V, and xi0, round energy outward to multiples of 1e-10. The fixed coefficients' certified energy interval is [0.0265572579,0.0265572580] Ha/e.

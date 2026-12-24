# Higher momentum cutoff plus selected CI for 3D HEG, N=14, r_s=.7

Target: HEG3D/sc_14_P_7_7_0.7, periodic simple cubic Gamma, fixed 7+7 spins, zero total momentum, Hartree per particle. Research-index/data/progress.csv lists patunz 1.51500656±0.0001272345 Ha/e, untouched in current research snapshot; upstream open PR search returned no exact matching identifier. This work is a new deterministic finite-cell variational upper bound, not an exact ground state, an official acceptance, or a thermodynamic-limit result.

## Finite Hamiltonian, orbital and determinant spaces

N=14 and cell length L=(4*pi*N/3)^(1/3)*r_s. Normalized plane waves have integer momentum m, physical k=2*pi*m/L. Basis includes all |m|²<=25: 515 spatial orbitals, 1030 spin orbitals, sorted by (norm², mx,my,mz), up first then down. HF reference occupies 0 and the six unit axes per spin. First concatenate reference and all unique double excitations preserving each spin count and summed momentum, sorted by integer bitset (reference first). This constitutes 28,973 determinants. Then add 3,000 selected connected triples/quadruples, previously ranked by estimated perturbative residual using the two endpoint densities .5 and 1 from the C12 CID eigenvectors (top 120 parent determinants). The selected determinants were mapped to larger orbital IDs using unchanged spatial ordering and spin offset. Their explicit occupied orbitals are stored in extra_C25.txt, sorted ascending determinant bitset. The complete finite variational subspace is 31,973 determinants. Basis selection is part of optimization only; its validity does not depend on the numerical ranking.

All Hamiltonian matrix elements within this subspace are retained. The selected subspace is a subset of the full continuum Hilbert space and therefore its Rayleigh quotient is an upper bound. The matrix uses

    H=(2*pi²/L²) T + (1/(pi*L)) V + (N*xi/(2*L)) I.

T is the diagonal sum of integer squared momentum norms. Neutral periodic Ewald V excludes q=0. Diagonal V is minus sum over same-spin pairs of reciprocal integer squared momentum transfer. The antisymmetrized matrix element between each ordered occupied i<j and created a<b is delta_spin(a,i)delta_spin(b,j)/|m_a-m_i|² minus delta_spin(a,j)delta_spin(b,i)/|m_a-m_j|² omitting zero transfer, restricted to equal spin counts and total vector momentum. Multiply by sign of c†_a c†_b c_j c_i (annihilate i,j, create b,a, each sign the parity of preceding occupied orbitals). Both off-diagonal Hermitian entries contribute to the expectation. No higher excitations outside the chosen space enter the Rayleigh calculation.

The official verifier Ewald/HF normalization is independently checked in the prior cutoff12 package, using official code hf_energy. Matrix rules are the same as previous independently exact-audited 3D contraction; direct unsymmetrized second-quantized Coulomb action versus sorted-pair formula matched all 729 entries on a smaller exact test. The new optimized evaluator also exactly reproduces the old C12 certified rs=.1 interval [106.9014666393,106.9014666394] when loaded with the previous C12 exact integer coefficient vector (see check_C12 logs/artifacts).

## Candidate optimization and replay

To rerun the numerical smallest Ritz calculation for this fixed subspace:

    g++ -O3 -std=c++17 build.cpp -o build
    ./build 25 extra_C25.txt
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python ritz.py 25

The sparse builder uses sorted-pair momentum groups and bitset determinant lookup. The matrix has 11,392,589 nonzeros and is symmetric. The fixed-seed SciPy ARPACK solve reports eigenvalue and residual; the winning .7 vector residual per electron was 4.927428702944315e-11 Ha/e, and Ritz value 1.5144559079038864 Ha/e. However, the rigorous proof does not rely on a spectral lower bound or the eigensolver. The exact archived integer amplitudes (scale 10^12 rounded from trial) specify a fixed valid state. The vector is stored in winning_C25.json.gz; rerun of eigensolver is not needed for certification.

## Rigorous exact Rayleigh evaluation

Compile checked integer evaluator, extract the supplied integer coefficients, and evaluate:

    g++ -O3 -std=c++17 cert_cpp.cpp -o cert_cpp
    python - <<'PY'
    import gzip,json
    d=json.load(gzip.open("winning_C25.json.gz","rt"))
    open("coeff_C25_rs0.7.txt","w").write("\n".join(map(str,d["rows"]["0.7"]))+"\n")
    PY
    ./cert_cpp 25 extra_C25.txt coeff_C25_rs0.7.txt > contraction_C25_rs0.7.txt
    python cert_math.py contraction_C25_rs0.7.txt

The exact evaluator independently checks represented spin population 7+7 and zero momentum for every determinant, unique extras, coefficient count, and |c_d|<=10^12. Its signed 128-bit integer products are bounded (<2*10^24 for a pair; <=350*10^24 for kinetic diagonal) and every accumulator addition uses the compiler's overflow-check builtin with assertion. No overflow occurred. The exact integer outputs are norm Z=sum c_d², diagonal kinetic numerator, and each integer Coulomb numerator grouped by squared transfer s. The latter reconstructs exact rational V=sum_s numerator_s/(s Z). All matrix contraction arithmetic is integer; trivial orbital-loop bound int(sqrt(25))=5 is exact. The helper cert_math.py bounds pi by Machin identity/rational alternating series, uses integer cube root to bound L, and encloses Ewald xi for unit cube with alpha=sqrt(pi):

    xi=-3 + sum_{m!=0} [erfc(sqrt(pi)|m|)/|m| + exp(-pi|m|²)/(pi|m|²)].

Take all m in [-2,2]^3 excluding zero. Use rational Taylor bounds for exp/erf, integer sqrt floor brackets and Mills erfc(x)<=e^(-x²)/(sqrt(pi)*x) for omitted lattice points. Union bound excluded cube by 3 directions, sum exp(-pi|m|²) <= 3*[2exp(-9pi)/(1-exp(-7pi))]*(1+2exp(-pi)/(1-exp(-3pi)))². This yields independently enclosed xi approximately [-2.8372974794808763,-2.837297479478507]. Interval arithmetic encloses energy of this exact rational trial and rounds outward to multiples of 1e-10.

The exact Rayleigh interval pertains to the rational trial state, not the restricted lowest eigenvalue and not a lower bound to true ground energy. Use the upper endpoint as the certified variational result.

## What did not work

Plain C16 CID (13,337 determinants) yielded no new passing rows; e.g. .7 1.5151777715, still above listed. Prior C12 selected only 1.5151162574, also losing. Higher virtual momentum plus selected triples/quad brought .7 to a clear win. At combined C25, .5 3.41390433777, .8 1.07141492969, .9 0.77646894279 and 1 0.57182835493 remain above listed. These are exploratory Ritz values only and no claims are made for them. The C25 method is not size extensive, and no infinite-system extrapolation is justified.

## Certified result, r_s=.7

    Rayleigh energy interval [1.5144559079, 1.5144559080] Ha/e.
    Claimed deterministic variational upper bound: 1.5144559080 Ha/e.

Relative to patunz's listed central value, the upper bound is 0.0005506520 Ha/e lower, 4.32785 of the listed error bars. No exact ground-state value is claimed; no official verification/acceptance is implied. The checked exact C++ contraction counted 5,680,308 unordered off-diagonal contributions (see cert_C25.log) and the rigorous arithmetic result appears in certificate_C25.log.

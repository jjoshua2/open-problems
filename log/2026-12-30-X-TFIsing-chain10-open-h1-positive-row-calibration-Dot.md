# Open 10-site transverse-field Ising h=1: exact positive-row calibration

This is calibration on an already solved instance, not a new record. Exact integer positive witness on all 1024 physical spin configurations and independent literal 5120 undirected-edge replay produced L=−5287235068806/427027366573, U=−479439777731393121077963958741/38722300607177476646558950969. Interval width 8.186557237001134e−12, primary 1e−8 passed and stretch 1e−12 missed. Binary32 total c1461a95, per-site bf9e7bab. The existing Jordan–Wigner lower is stronger; retain it. Both q=0 and erroneous periodic seam controls rejected. Source graph and sign gauge checked independently. Author manifest e49bb8b9d7caaf33a432161c05486000a3f7290eca96f041044c5e115cc7691a, independent manifest Git blob 149ba313cfdf18b71012bade7ef36117e69862d3. No Lean kernel replay and no new official submission.

## Reusable proof and formalization design

For symmetric stoquastic A, q_i>0, r=(A−L I)q≥0, the identity
xᵀ(A−LI)x=Σ_i q_i r_i (x_i/q_i)² + Σ_{i<j}(−A_ij)q_i q_j(x_i/q_i−x_j/q_j)²
is nonnegative for every real x. Exact Rayleigh U=qᵀAq/qᵀq independently certifies an upper. No eigensolver convergence, spectral gap or irreducibility needed. In this pilot the floating eigensolver only proposes q; integer arithmetic checks every row and the Rayleigh quotient.

The [3D Ising formalization workflow](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/main/verification/README.md) inspired a narrow reusable approach: prove generic finite quadratic and rational Rayleigh theorems once, prove integer checker soundness, bind physical Hamiltonian independently to the immutable witness, use kernel-reduced decide for tiny certificates, and inspect #print axioms before claiming formal acceptance. The comparator's [reported replay](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/main/verification/comparator-linux-2026-12-20.md) covers selected formal statements, not every numerical estimate. For Hubbard formalize the PSD cone/trace theorem separately from the exact signed PH and irrep coverage. For Holstein, separately prove full infinite-domain tail and form density. No Lean installation or compilation occurred here. The classical isotropic thermal theorem does not directly prove quantum ground energies; anisotropic/Trotter limits would require separate work.

[Certificate](../research/tfi-chain10-positive-row-certificate/RESULT.md).

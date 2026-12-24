# Pyrochlore two-core/two-star rigorous lower bound

For six QMBL nearest-neighbor spin-1/2 Heisenberg pyrochlore primitive periodic cells (48/64/96/108/192/256 sites), independently certified **E0/N >= -6213/10720 = -0.579570895522388** in physical S·S units. This strictly improves the earlier five-tetrahedron star certificate -0.59942/site. Multiply by 4N for the QMBL Pauli total energy. This is a lower bound, not a new trial state. No claim to beat third-party tighter certificates.

## Local inequality

Let two tetrahedra share a single vertex (seven core spins); attach the other six tetrahedra incident to their six unshared vertices. Each attached tetrahedron consists of its shared core spin plus three otherwise distinct outside spins. The 25 actual spins have a Hamiltonian with the two core tetrahedra weighted 37/10, remaining six weighted 1. Entries correspond to the nearest-neighbor physical Hamiltonian S_i·S_j, J=1.

The three outside spins of an arm decompose into total spin T=1/2 or 3/2, since their triangle Hamiltonian is (T²−9/4)/2 and their interaction with a core spin is S·T. Their internal energy is −3/4 and +3/4, respectively. In a T=3/2 block the arm's core coupling has minimum −5/4, so the whole arm ≥ −1/2 I. This bounds that block below by the ground energy of the remaining core and other arms minus 1/2. For the corresponding T=1/2 block, take a normalized ground state of the remaining system tensored with the maximally mixed added spin. Its core coupling has zero mean and triangle term −3/4. Thus the T=1/2 block ground energy is ≤ the remaining ground energy −3/4, strictly below the T=3/2 block's lower bound. Apply repeatedly to replace every high-spin arm; the minimum over all spin blocks is attained with all six T=1/2. Multiplicity of the spin-1/2 representation does not affect energies. This leaves thirteen spin-1/2 degrees of freedom. Spin rotation symmetry and the odd spin count ensure that the S^z=−1/2 sector contains a member of every irreducible spin multiplet, so its 1716×1716 lowest eigenvalue equals the entire reduced Hamiltonian's ground energy.

With integer Pauli matrices A (the two core tetrahedra, weight 1) and B (six arm couplings, weight 1), H=(37A+10B−180I)/40. We certify H≥−6213/400 using M=1000(37A+10B)+441300I, which is a positive multiple of H+6213/400 I. The generator rounds a numerical Cholesky factor to integer R at scale 32768. The independent checker computes D=M·32768²−RRᵀ with exact int64 arithmetic (Cauchy–Schwarz and explicit bounds rule out intermediate overflow). D is symmetric and strictly diagonally dominant with positive diagonal. Therefore M positive definite. The proof is not a Lean formalization; no floating eigensolver or Cholesky tolerance enters the independent acceptance check.

## Finite embedding certificate

The geometry checker reconstructs the verifier's scaled FCC positions, enumerates nearest neighbors by exact integer squared distance, and decomposes each bond into exactly one tetrahedron. It enumerates neighboring core pairs, rejecting any self-overlapping arms on narrow tori. Every retained cluster is isomorphic to the 25-spin cluster above. It verifies that all physical bonds receive exactly the same accumulated integer weight: for the 48/64/96-site cells this is 67, for 192 it is 134, for 108/256 it is 268 (divide all by 10). The number of valid clusters is N/4, N/2, or N respectively, and every cover weight is 268·clusters/N. Thus H_global ≥ clusters·(−6213/400)/(cover/10), giving E0/N ≥ −6213/10720 for every six cells. No assumption that all cluster orientations survive the finite torus is made.

## Reproduce

Python 3 + NumPy + SciPy. From this directory run:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python double_star_certificate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_double_star.py
```
First script regenerates the witness (`double_star_R.npy`) without needing a download; second checks the stored witness with integer-only arithmetic and a separately constructed Hamiltonian and exact finite embedding. Run on CPU; no GPU or random samples. See `verify.log` for exact checker outputs. `double_star_scan.py` and `star_scan.py` were numerical screening only. The original five-tetrahedron proof remains in the historical registry.

# Proved energy bounds without sampling

Rigorous lower bounds on ground-state energies, and matching upper bounds where a small calculation can
give them. No Monte Carlo enters any proof. Everything runs on a CPU.

| folder | systems | what is proved | how |
| --- | --- | --- | --- |
| `quantum-dot/` | two electrons in a 2D harmonic trap, seven traps | both sides, 14 digits | power series in interval arithmetic, positive function |
| `atoms-sto3g/` | eight atoms in the STO-3G basis | both sides, 2e-12 Ha apart | the full matrix in interval arithmetic |
| `holstein/` | one electron on Holstein rings | both sides, gap from 6e-11 to 8e-6 of the hopping | positive trial functions |
| `chains/` | J1-J2 chains with 24 or more sites | lower side, 0.03% to 0.18% below the best energies | marginals of a compressed cluster |
| `magnets/` | kagome, shuriken, Shastry-Sutherland, square J1-J2 | lower side for every periodic cell that holds the cluster | cluster marginals, exact fractions |
| `squares/` | square J1-J2 magnets of 64 to 196 sites | lower side for each cell and coupling, 0.6% to 4% | sums of squares |
| `squares-wide/` | 8x8 and 10x10 again, and what follows for larger and open squares | lower side, 0.4% to 4% | sums of squares with more operators |
| `square-range/` | square J1-J2 magnets with sides of 14 or more | lower side, one certificate for all sizes | sums of squares, operators of limited range |
| `open-squares/` | squares with open edges, cylinders, large periodic squares | lower side, about 1% to 2% for J2 <= J1/2 | mirror argument, corners + edges + interior; sums of squares |
| `entropy/` | kagome, shuriken, honeycomb, Shastry-Sutherland, pyrochlore; which triangular cells the triangular thread's certificates cover | lower side for the infinite lattice and every cell that holds the cluster, 1.3% to 11% | an entropy condition on one cluster of 13 to 16 sites |
| `entropy-fermions/` | Hubbard and t-J squares, periodic and open, an open chain | lower side for every density (a line in the density), 4% to 31% | the entropy condition for electrons |
| `fermions/` | Hubbard squares, any density, U and t' | lower side, 2% to 30% | sums of squares of fermion operators, any size |
| `fermions-wide/` | the same cells again | lower side, 1.6% to 27%, about 14% at U = 8 and density 7/8 (15% to 17% before) | the same with five-electron operators on three sites |
| `fermions-cells/` | the same cells, 163 of 168 improved on 30 December 2026 | lower side, 0.6% to 23%, middle 9.4%; 7.3% to 8% for large cells at U = 8 and density 7/8 | matrix elements in a box of up to 11 sites, one certificate per small torus, a search that converges |
| `ising/` | transverse-field Ising squares | lower side, 0.03% to 0.35% | mirror argument, exact small cells, sums of squares |
| `bose-hubbard/` | Bose-Hubbard squares | lower side, 0.5% to 4.5% | sums of squares, no cut in the occupation |
| `dilute-gas/` | the electron gas at low density, 3D and 2D, closed cells and large ones | lower side, 5% to 24% | the zero-point motion of electrons that keep apart, found in the smeared electric field |
| `hydrogen-chains/` | 16 to 30 hydrogen atoms in a row, STO-3G and STO-6G | lower side, 0.2% to 0.7% (14% to 39% before) | sums of squares of operators on two electrons and on three nearby orbitals |
| `magnets-sos/`, `mirror/` | tries that gained little | see their REPORT.md | |

`RESULTS.md` lists every number that is the best registered floor today, `bounds.csv` has the same rows for a program; `python3 table.py /path/to/research-index` writes both
from the project's registry. Each folder's README or REPORT gives the proof, and a `breaker/` folder holds the work of a separate agent that tried to break it, with
its own programs. `replay.sh` checks everything again; every folder also has its own replay command.

## The main methods

**Sums of squares.** In a ground state <O'O> >= 0 for every operator O, <O'(H - E0)O> >= 0, and <[H, A]> = 0. We look for a positive combination of such
statements that adds up to H minus a number. That number is a floor. The search uses a solver whose result is not trusted; the proof multiplies everything out
again, shows that the stored matrices are positive, and pays for every leftover term with the largest size it can have. After J. Wang et al. (arXiv:2604.01555)
and the plain-square certificate of mrcoven94 (Left to Solve #277352).

**Entropy of one site given its neighbours.** Average a ground state over all lattice symmetries. On a cluster made of c and A, S(cA) - S(A) >= 0 if a symmetry
that keeps c moves A off itself. Together with the consistency of the cluster's marginals this gives a floor from one eigenvalue. The condition is due to
Poulin and Hastings (PRL 106, 080403, 2011) and Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201, 2024). The project's thread on the triangular magnet found
how well it works for lattice magnets.

**Open edges and small exact cells** (`open-squares`, `ising`). Writing a Hamiltonian with a mirror as left + right + coupling, the ground-state energy is at least the mean of
two others: the left half joined with its own mirror image, and the right half joined with its own (reflection positivity). Repeating this cuts a large open square into small cells
that hold its corners, edges and interior. The small cells are solved exactly with a positive trial function (Ising) or get floors from sums of squares (magnets).

**Zero-point motion from the electric field** (`dilute-gas`). For any real vector fields A_i, the kinetic energy sum p_i^2 is at least sum (div A_i - |A_i|^2). We take A_i proportional to the
smeared electric field that the other electrons make at electron i, divided by the square root of a local count of neighbours. Its divergence gives a constant like the zero-point energy of a
crystal, |A_i|^2 is paid with a part of the Coulomb energy, and what remains is one inequality for a function of the distance of two electrons.

**Conditions on pairs and triples** (`hydrogen-chains`). In a finite basis the Hamiltonian is a sum of squares of operators on pairs, holes, particle-hole pairs and nearby triples plus a rest with two electrons.
With N electrons the rest is at least N (N - 1) / 2 times its least eigenvalue on pairs.

## Rounding

Three standards are used:

- **exact**: integers and fractions only, or intervals with outward rounding (`quantum-dot`, `atoms-sto3g`, `magnets/proof.py`).
- **double with allowance** (`holstein`, `chains`): each final check is a short sum of positive terms, evaluated in
  double precision, with 1e-12 of the sum of all magnitudes subtracted. That is over 100 times the error
  such a sum can make. The iteration that found the trial function needs no accuracy at all.
- **double with every rounding error bounded** (all other folders): the number of operations behind each coefficient is counted, positivity is shown with a
  Cholesky factor whose own error is bounded, and the sum of all possible errors is subtracted. Floors are then rounded down.

## Two facts used throughout

**Positive trial function.** If every off-diagonal element of H is zero or negative and f(x) > 0 for every
configuration x, then E0 >= min over x of (H f)(x) / f(x). It holds because
<psi|H|psi> = sum |psi|^2 (Hf/f) + (a sum of squares). f need not be normalizable. (Barta 1937;
Collatz and Wielandt for matrices.)

**Leaving configurations out.** Split the configurations into kept ones S and the rest O, with H = [[A, B], [B', C]].
If C >= v > T as an operator, with v diagonal, then E0 >= min(T, lowest eigenvalue of A - B (v - T)^-1 B').

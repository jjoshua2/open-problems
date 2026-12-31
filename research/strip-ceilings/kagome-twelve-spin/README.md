# Certified upper bound for the spin-1/2 kagome Heisenberg antiferromagnet

`run.py` proves **-1/2 <= e_0 <= -0.4352** per site (J = 1). The contribution is the upper end. On 30 December 2026 the best upper end we found among the
open submissions was -0.43433 (#414827); our earlier one is -0.43394 (#355117). The lower end is the elementary one; #359114, #382474 and #414826 have stronger ones.

NumPy and mpmath only. With Python 3.12 and numpy 2.2.6 it takes about 6 minutes on one core of a 2.3 GHz Xeon, with a peak of 1.16 GB of memory. The last run gave -0.4352443 with an error of at most 3.1e-06.

## The state

Cells (x,y) hold A, B, C, and the triangles are A(x,y), B(x-d,y), C(x,y-d) for d = 0, 1. The lattice is cut into identical strips four rows of cells wide. The C sites between two strips belong to
the upper strip (larger y) for even x and to the lower one for odd x. Every strip carries the same infinite matrix-product state with period 24 sites, full spin-rotation symmetry and 360 multiplets on a bond.

One layer of gates then acts across every seam. With h and h+1 the rows of cells on both sides of the seam, the gate of block X acts on twelve spins: the ten spins of the two neighbouring bow ties around C(2X,h) and C(2X+1,h), that is
A, B of the cells (2X,h) and (2X+1,h), both C, and A(2X,h+1), B(2X-1,h+1), A(2X+1,h+1), B(2X,h+1), and the two sites C(2X+1,h-1) and C(2X,h+1), which close one more triangle with them in either strip. The gate is a real orthogonal 4096 x 4096 matrix that commutes with
rotations, the same for all blocks. It is given by one orthogonal matrix for every total spin (132, 297, 275, 154, 54, 11 and 1 multiplets).

**What is new here** compared with #355117:

* One twelve-spin gate per two bow ties, instead of two layers of five-spin gates. On the same strip state (160 multiplets, not adapted to the gates), single bow-tie gates give -0.43350, gates on the ten spins of the bow ties -0.43421, and with a strip adapted to these
  ten-spin gates, -0.43446 becomes -0.43491 with twelve spins. The energies after adapting everything are -0.43473 (ten) and -0.4352443 (twelve).
* The gate is stored in 110 kB: its matrices are written between the eigenvectors of two Heisenberg models on the twelve spins, in which about half of the columns carry all but 1e-5 of the weight of the state in front of the gate. Every
  column has its own step, finer for more weight.
* The strip is found in the exact field of its seams: the derivative of their energy with respect to the densities of the strip's edges, an operator on up to twelve spins, turned into a matrix-product operator with total-spin labels and
  compressed to 23 channels by weighting its left and right parts with the state (`FIELD`). It was iterated offline with the gate. The state itself is not stored; `search` grows it from a seed of 16 multiplets.

Cutting the lattice into four-row strips joined by small gates is the layout of #267515, #272856, #286904 and #296279. The exactly stationary channel (below) is the idea of #272856. #399403, #401942, #411347 and #414827 extend our
#355117 with six-spin gates and larger strips. No code or numbers of theirs are used here.

`Strip`, `Stored`, `search`, `FIELD`, `SEED`, `GATE` and everything that builds the gate from `GATE` are not trusted. Any numbers they produce give a valid bound.

## The bound

Let u = 2^-53. An operator multiplet X = (X_m), m = -r..r, has size |X| = (sum_m |X_m|^2)^(1/2), with the spectral norm for observables and the trace norm for densities.

**Isometries.** Site y has blocks A[j,k], from bond spin k (doubled) to bond spin j and one spin 1/2. The full tensor is A[j,k] times Clebsch-Gordan coefficients, so it is an isometry when, for every k, the blocks stacked over j have
orthonormal columns. `isometry` makes them orthonormal to rounding and bounds the distance eps to the exact isometry of the polar decomposition. That exact isometry defines the state. Each use of a site is charged 3 eps.

**Exact stationarity** (idea of #272856). Spins are emitted from right to left. One period maps the bond density by T, a trace-preserving completely positive map. The bond density is rho = sum over k of rho_k x 1/(k+1), and in these blocks
T acts as rho_j -> sum_k A[j,k] rho_k A[j,k]^T for each site. Let p = 1e-8 and Y = rho - (1-p) T(rho). `Channel` checks Y > 0: the computed Y is within a small bounded distance of p times the maximally mixed state, whose smallest
eigenvalue is p/D (D the number of bond states). The strip is defined by the channel that applies the period with probability 1-p, and otherwise emits 24 maximally mixed spins and prepares Y/Tr Y. It leaves rho exactly invariant, since
Tr Y = p Tr rho. Hence every reduced density of the strip follows from rho at the end of the period of its last spin, for any length of strip. Replacing the channel by T costs 2p in trace norm per period. Dividing by Tr rho is charged in `start`.

**Variational principle.** On periodic L x L cells with L a large multiple of 4, cut every strip at one place, start it in rho there, and omit the gates across that cut. This is a mixed state of the finite system. All but O(L) bonds have
the energy computed here, so e_0 is at most this energy per site.

**Which bonds.** `all_terms` sorts the 48 bonds of one period: 20 touch no gate, 18 lie inside a block, 8 join a spin of a block to a site without gate in the same strip, and 2 join neighbouring blocks (one in either strip). It checks that every site has
four bonds, that no two gates overlap, and that no bond reaches two seams.

**Reduced densities.** The operators on n spins that commute with rotations have an orthogonal basis of "paths": at every spin take the identity or the vector 2S, and couple to total rank h_1, h_2, ..., h_n = 0 with Clebsch-Gordan
coefficients. All paths have the squared Hilbert-Schmidt norm 2^n, up to the powers of two that `density` divides out. The density is the sum over paths P of <P> P / |P|^2. `half` and `pieces` contract all paths from both sides and `density` joins the halves.

A multiplet of rank r on a bond is stored by its reduced blocks X(a,b), in the normalisation X_m = sum X(a,b) x tau_m(a,b) ((a+1)(b+1))^(1/4), where the Clebsch-Gordan tensor tau(a,b) has norm one (doubled spins). One site then acts as
X'(c,d) = sum w A[a,c]^T X(a,b) A[b,d], where w is a contraction of Clebsch-Gordan coefficients. `weight` evaluates it with 40 digits and rounds once. For densities the blocks are scaled by ((a+1)(b+1))^(1/2), which gives the same rule in
the opposite direction with the same w.

*Only blocks with a <= b.* Exchanging the two bond spins changes w by a sign: w(r,h; b,a,d,c) = s (-1)^((a-b+c-d)/2) w(r,h; a,b,c,d) with s = 1 for the identity and s = (-1)^((r+2-h)/2) for a vector (`signed_weight` checks it for every
weight used; it says that spins at different sites commute and that S_m^T = (-1)^m S_-m). So, by induction, X(b,a) = s_P (-1)^((a-b)/2) X(a,b)^T for the stack of every path P, with s_P the product of the signs along the path; it holds at
the start, where X is the identity or the symmetric rho. In the product of the two halves, paths of opposite sign give zero and the others count blocks with a < b twice.

**Rounding.** `product` splits both factors so that their leading parts multiply exactly, and returns a bound on the Frobenius norm of the error. `step` adds these up for every block, and over blocks in quadrature, since blocks are
orthogonal. It turns reduced blocks into full operators with the factor sqrt(k+1) <= sqrt(10) (observables), times sqrt(D) for densities (where the scaling only helps), since the bond spins are at most 9/2. The bound is for the whole stack
of paths at once: the root of the sum of squares. In exact arithmetic a step without a vector does not increase |X|, and a step with one multiplies it at most by the size of 2S, 5^(1/2) = `KAPPA`, summed over the ranks it can lead to, because
the coupling r x 1 -> h is unitary. So the exact stack over n spins has size at most `SIZE`^n with `SIZE` = 6^(1/2), which multiplies the isometry errors and the errors of the other half. If the errors of the <P> have root sum square d,
the density has trace-norm error at most 2^(n/2) (sum d_P^2/|P|^2)^(1/2) = d.

**Gate.** `gate_error` bounds the distance from the numerical gate to one that is exactly orthogonal and exactly invariant, whatever the origin of the numbers: the average of R G R^-1 over all rotations is invariant. Every rotation of an
even number of spins 1/2 has an angle of at most pi, so the average is at most pi |[G,S]| away. Its polar factor is orthogonal, still invariant, and no further away than |G^T G - 1|. This exact gate defines the state.

**Seams.** The gate conserves S^z and is kept in sectors, which `gate` makes exactly symmetric under turning over all spins. The gate and the densities commute with rotations, so <S_i.S_j> = 3 <S^z_i S^z_j> everywhere. The two strips at a seam are independent. Write operators and densities with one index (bra, ket) of size 4096 for six spins. Then a bond inside
a block is l^T h r, with l, r the densities of the two sets of six spins and h the bond dressed by the gate; a bond from a spin i to a site p without gate is 3 v^T X_i r, with X_i the dressed S^z_i and v the density of the six spins times S^z_p; and a bond
between neighbouring blocks is 3 tr(L^T X_i R X_j^T), with L and R the joint densities of the twelve spins of two blocks in either strip. These are products of 4096 x 4096 matrices, split into 13 blocks by the change of S^z; their rounding is bounded with Frobenius norms. A density error costs at most 3/4 of its
trace norm per bond, the spectral norm of S_i.S_j, and an error e of a gate at most 2e per gate in trace norm. The total allowance is added to the energy before the claim is compared, in rational arithmetic.

**Lower end.** The spins of a triangle have total spin at least 1/2, so its three bonds add up to at least -3/4, and there are two triangles for three sites.

## Tests

* A separate program computes all 48 bonds one by one from the definition of the lattice, in ordinary spin states, with its own geometry, densities and gate contractions. It shares only the numbers of the strip tensors and of the gate. On two random strips with these gates and two with random rotation-invariant gates (weaker resets of 1e-11 for the test) both agree to 12 digits after the point.
* With a gate that acts on ten of the twelve spins only, the fitting program gives the energy of our earlier program for ten-spin gates to 7 digits. A separate program confirmed that earlier one to 12 digits on six random strips.
* The densities, isometries and allowances are the code of our #360576, where they were tested against state vectors and 80-bit arithmetic.

## Assumptions

IEEE double precision, rounding to nearest, and matrix products formed from ordinary sums of products in any order (not Strassen), as in NumPy's OpenBLAS.

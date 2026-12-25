# Quantitative rigorous excitation intervals, Majumdar–Ghosh chain

Research-only, not a QMBL score or a new proof of gap existence. Hamiltonian
H_MG=sum_i(S_i·S_{i+1} + 1/2 S_i·S_{i+2}), spin one-half, J1=1, PBC even
N. This is between actual QMBL J1J2/chain_100_P_0.4 and _0.6, not an
official .5 instance. Energies below are gaps above the ground manifold
(not per-site, not Pauli storage). Let P_i project three consecutive
spin-1/2 onto total spin3/2. Then shifted physical H'=H_MG+3N/8=(3/4)H,
H=sum_i P_i, by exact identity P_i=1/2+(2/3) sum of three pair spin products.
Each full singlet covering annihilates every P_i. Gap existence and the
open-chain kernel characterization are established by Affleck, Kennedy,
Lieb and Tasaki, Commun. Math. Phys. 115 (1988), Sect.5, in particular
their theorem 5.1 and even-open five ground states:
https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-115/issue-3/Valence-bond-ground-states-in-isotropic-quantum-antiferromagnets/cmp/1104161001.pdf .
Acknowledged also Nachtergaele arXiv:cond-mat/9410110. The 1988 theorem
states a positive constant, not a numerical endpoint.

## Closest quantitative comparator

Merged Foundation-0/point-charges #36:
https://github.com/Foundation-0/point-charges/pull/36 .
Pinned merged commit e0ab879, file studies/split_gauge/spin.md blob
a31408dd960dcea6b15e1b4b123158e48a5a152f gives H=sum P gap >=13/125
for even N>=12, using split eight-site pair coefficients; seven-site
13/200 is weaker. search.txt blob ec1ff2ad63db1abc11dccf104af1a79cf067c2ca
contains literal MG8 coefficient row. We independently reconstruct their
six-projector symmetric matrix from that row and prove the exact M0
PSD by rational LDL with zero pivots (67 positive, 3 zero). Their
projector units correspond to **39/500=.078 physical**, not .104.
comparator.py and log record this independent credited replay.
No copied external code. This is the strongest explicit quantitative
prior found in our search, not a claim of exhaustive literature review;
our new method slightly exceeds it for compatible finite/TDL sequences,
while retaining their stronger finite lower wherever ours loses.
Research repo is not peer-reviewed. Cite the merged PR, not stale site banner.

## Exact local window gap

For even open n=8,10,12, the zero-M sector has three explicit integer
ground vectors: full nearest-neighbor singlet product A, shifted internal
singlets with endpoints up/down or down/up (B basis). Their exact
3x3 Gram determinant positive and sum weighted P annihilates all.
Even chain SU(2) irreps integer, so checking M=0 suffices for every spin
multiplet. Exact sparse matrix 3P_i on each triple is all ones within
three-state local magnetic blocks and 3 on all-up/down configurations.
For weighted H_w=sum w_i P_i, prove gap by adding a positive dyadic
G G^T lift of explicit zero vectors G, then subtracting 3γ from 3H_w.
On complement lift vanishes; positivity proves H_w>=γ(1-G_projector)
and that its exact kernel is the known span. Local weights positive.
Cholesky factor proposal of matrix with explicit dyadic reserve μ is
rounded to integer matrix V (denominator Q=2^22), all Gram products
now exact int64, squared row norms bound all dot products and avoid
overflow, signed residual row-sum integer checked <=μ Q². Thus PSD
deduced from exact integer arithmetic, not numerical eigenvalues.
Unweighted exact local γ8>=1249/4096, γ10>=261/1024, γ12>=29/128.
The weighted optimum for n8 was screened numerically by maximizing
γ/W, W=sum weights, then rounded to weights [39,38,51,51,38,39]
with W=256. Exact γ8w>=3415/256. The latter is essential to beat
the comparator (approx 2.46% increase in gap/weight ratio).
All local integer checks PASS, including weighted case.

## Exact overlap and coarse gap

For an even open interval the full ground span has five integer
valence bond vectors: pattern A and four shifted internal-singlet
states with free endpoints. For adjacent supercells of lengths
a,b,c (all even), denote local two-cell ground projections G_L/G_R
onto AB/BC and G_U onto union ABC. Since each triple in union is
contained in AB or BC (b>=2), G_U is the intersection once its
dimension is certified. Construct sparse exact integer frames L,R,W
for the three spans, with spectators on remaining cell.
coarse.py/coarse_mixed.py compute exact Gram inverses and prove W lies
in both other spans by exact projection norm equality. On L frame
the Gram of G_L G_R G_L - G_U is
C (R^T R)^−1 C^T - E (W^T W)^−1 E^T, C=L^T R,E=L^T W.
Clear denominators, check positive definite epsilon²(L^T L) minus this
matrix by exact fraction-free Bareiss in every magnetization block.
epsilon<1 implies intersection has no additional dimension (else
would have eigenvalue1 after subtraction). Thus principal overlap
norm ||G_L G_R-G_U||<=epsilon. For a=b=c=4, exact epsilon<=63/256;
all6 epsilon<=509/4096; mixed triples (4,4,6),(6,4,4),(4,6,4)
epsilon<=255/1024. Exact finite frame construction, no empirical gap.

Let Q_i=I-G_{cell i,i+1}. For adjacent terms, the nontrivial principal
angles of complementary projector ranges equal those of their
ground projections, excluding intersections. On each two-dimensional
angle block with cosine t<=epsilon, eigenvalues of Q_i+Q_j are 1±t,
so (Q_i+Q_j)^2-(1-epsilon)(Q_i+Q_j)>=0, equivalently
{Q_i,Q_j}>=−epsilon(Q_i+Q_j). Trivial common ranges also satisfy it.
Nonadjacent Q commute (disjoint cells) and give nonnegative anticommutator.
Consequently K=sum_i Q_i has K²>=(1−2epsilon)K. Every original triple
is included in a two-cell window, so ker K=ker H and K>=
(1−2epsilon) projection onto their common orthogonal complement.
All rings below have at least three cells and no local double-count.

For N=4k, k>=3, use length4 cells and weighted eight-site local
h_i with W=256, gamma8w=3415/256. Sum inequality h_i>=gamma8w Q_i
over cells and over all N physical translates. Each original projector
appears exactly k W times. Therefore H'>=(3/4)*4 gamma8w/W *
(1−2epsilon4) P_global, gap lower **665925/8388608=.0793844461**.
N=6k similarly with unweighted 12-site window gives a valid but slightly
weaker candidate (we retain its verified proof).

For N=4k+2>=14, one cell of length6 and k−1 length4. All ordinary
windows length8, two special windows length10 with uniform weights32
so W=256 also. Their exact gap gamma10w=32*(261/1024)=261/32
by the unweighted proof. epsilon_mixed=255/1024 covers all adjacent
window pairs. At any translated tiling:
  sum h_i >= gamma8w K − (gamma8w−gamma10w) sum_special Q_i
            >= gamma8w(1−2em)P_global − (gamma8w−gamma10w) sum_special Q_i.
On summing all N translations, left = k W H. Each special sum Q <=
its h/gamma10w; total translated special h exactly 2 W H.
Move this defect term to the left, obtaining
  H' >= (3/4) N gamma8w(1−2em) /
       [k W+2 W(gamma8w−gamma10w)/gamma10w] P_global.
This direct all-even limit lower tends to **2632965/33554432=.0784684718**,
also below our multiples4 lower; hence uniform liminf over all even
N is >=.0784684718. Our finite mixed bound beats .078 at N>=514
(N≡2 mod4); for smaller mixed N use independently replayed credited
.078. Our multiple4 bound beats comparator for N>=12. Exact bounds.py
tables demonstrate this; no claim of strict improvement on every size.
Known finite-size gap criterion weighted range-3 pilot failed at small
local sizes; coarse overlap method outperformed it. Logs retained.

## Both spin-sector thermodynamic uppers: 1/4

Dimer spinon variational basis is well known, credited Shastry and
Sutherland and Lavarélo/Roux, arXiv:1407.3062
https://arxiv.org/abs/1407.3062 . We independently derive/check a
separated-wall finite wavepacket upper (not a new dispersion result).

Choose ordered unpaired spins at even x and odd y; cover outside
with pattern A, between x,y with shifted nearest-neighbor dimers.
Couple the unpaired spins to total S=0 or1, all other dimers
singlets. Keep left and right wall positions in disjoint finite windows
separated by at least several sites. The trial span is strictly spin
pure. The normalized overlap between configurations (i,j),(i',j')
(where i,j are wall position indices stepping by two) equals
s(i-i')s(j-j'), s(d)=(-1/2)^|d|. To see this, moving a wall across a
single dimer contracts two normalized singlet tensors; with oriented
epsilon matrix their transfer is epsilon²/2=−I/2 on the residual spin.
Iterating independently in the disjoint windows proves factorization
for either singlet or triplet coupling (identity on each unpaired spin).
Only the triple centered on each wall contains no full singlet. If a
bra wall is displaced, it has a full singlet on that ket-centered triple,
killing its projector. If the wall agrees, tracing the two nearest
neighbors (each in its own singlet and reduced I/2) leaves operator
1/2 I on residual spin by SU(2) and trace of rank4 projector P3/2.
Thus exact physical H' matrix is
  (3/8)[I⊗S + S⊗I],
where S_ij=s(i-j) and full Gram S⊗S. This argument holds as long
windows separated (including outside periodic arc) and whole exterior
covered. spinon_factor.py directly checks both spin sectors for 3x3
and4x4 wall-position grids via full integer bitwise triangle contractions:
674 total paired matrix entries match factor formulas.

Use coefficients (-1)^(i+j) for two windows each m positions.
Norm per wall S_m=m+2 sum_{d=1}^{m-1}(m-d)/2^d; energy upper =
(3/4)m/S_m ->1/4. First take large N even for each fixed m allowing
wall separation inside shifted region and outside arc both grow.
For triplet orthogonal to both ground singlets. For singlet,
subtract exact projections onto span of coverings A,B. Their linear
independence and completeness on rings follow from AKLT Sect5
open-chain characterization: on an even chain open span is A and
B internal dimers with endpoints free. Closing wrapping triple
forces endpoints of latter into a singlet (trace over neighbor spin
in internal singlet, any endpoint triplet gives positive P3/2).
A already satisfies wrapping constraints. For the localized spinon
singlet, overlap with A is one valence-bond transition loop inside
the switched interval of length2d+2, giving magnitude2^−d.
Overlap with B similarly decays with the outside arc. For fixed m,
sum finite m² terms and normalize (Gram independent of separation);
both overlaps vanish as N grows. Ground Gram offdiag |<A,B>|=
2^(1-N/2), so total projected norm loss vanishes. H' expectation
unchanged by removing zero-energy components. Then m→∞ gives
thermodynamic limsup spin0 and spin1 excitation energies each <=1/4.
No finite unprojected singlet gap claim. Exact localized 12/16/20/24
spinon trial matrices and integer seed replay also retained; their
finite-support upper bounds are weaker than separated-wall limit.
Combined new all-even TDL interval [2632965/33554432,1/4] for
universal and spin0/1 gaps above the two ground states. No ordering
between these sectors certified.

## Reproduction
Python, NumPy/SciPy, SymPy; no network for verification:
  python local_gap.py proof 8 1249/4096 1 1 1 1 1 1
  python local_gap.py proof 10 261/1024 1 1 1 1 1 1 1 1
  python local_gap.py proof 12 29/128 1 1 1 1 1 1 1 1 1 1
  python local_gap.py proof 8 3415/256 39 38 51 51 38 39
  python coarse.py 4 63/256
  python coarse.py 6 509/4096
  python coarse_mixed.py 4 4 6 255/1024
  python coarse_mixed.py 6 4 4 255/1024
  python coarse_mixed.py 4 6 4 255/1024
  python comparator.py
  python spinon_factor.py
  python spinon_upper.py verify spinon_trials.json
  python bounds.py
All final proofs exact integer/rational incl PSD residual Gram (int64
matrix products, exact magnitude limits checked). Floating eigensolve,
optimizer and Cholesky only propose certifiable witnesses. No external
repo changes or submissions.

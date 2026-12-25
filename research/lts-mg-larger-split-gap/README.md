# Larger split-pair spectral certificates for the Majumdar–Ghosh chain

Research-only, J1=1,J2=1/2, spin one-half. New quantitative uniform
lower of .109103679657 above the two dimer ground states, for all even
rings N>=20. No claim of new gap existence or leaderboard result.
Actual QMBL chain couplings .4/.6 flank this off-board reference.

Dependency: sibling lts_mg_spin_gap extracted from independent prior
archive lts_mg_quantitative_gap.tar.gz SHA256
4b4983546b3b29d5dfd3edde77043265a631039f1db352a213030dcba5905011.
This supplies exact local triple projector and ground-vector
construction, literature attribution, independent comparator and
singlet/triplet TDL upper 1/4. Prior package independently audited.

## Credit and mathematical certificate

This directly extends the **same split-pair certificate class**
from Foundation-0/point-charges #36 merged e0ab879:
https://github.com/Foundation-0/point-charges/blob/e0ab879/studies/split_gauge/spin.md
blob a31408dd960dcea6b15e1b4b123158e48a5a152f. Their source treats
H=sum_i P_i, triple maximal-spin projector, and proves alpha=13/125
on even N>=12 using eight-site window. Physical shifted Hamiltonian
H'=3/4 H so prior lower is 39/500=.078, independently replayed in
our previous archive. We use their operator criterion with new
optimized rational masks on larger windows, not claim originality
of the class. No copied external code. AKLT qualitative gap credited
in previous archive; no assertion of exhaustive best-known literature.

Let n denote physical sites in open window, k=n−2 triple projector
starts. Select a real symmetric rational k×k mask A with q_d=sum_i
A_{i,i+d} = 1 exactly for 1<=d<k. Verify the physical
local operator M(A)=sum_ij Aij Pi Pj >=0 (the coefficient matrix A
itself need not be PSD). On periodic ring N>=2k−1, each unordered
pair with distance below k has unique short orientation (for even
N this requires N>=2k). Summing translated local inequality gives
trace(A) H + sum_{d=1}^{k−1} R_d >=0, where R_d=sum_i {Pi,Pi+d}.
Add missing distance>=k terms, nonnegative because triple projectors
are disjoint and commute (k>=8). Thus H² >= (1−trace(A)) H.
Every nonzero eigenvalue of H is >=alpha=1−trace(A). Shifted physical
excitation gap >=3alpha/4. No need to infer from finite energy averages,
or restrict momentum or assume spin sector.

## Exact witness verification

Even open window has only integer SU(2) total-spin irreps, each occurring
in M=0. Triple projector SU(2) invariant, so exact local PSD in M=0
implies full PSD. Construct integer matrices P3=3 Pi exactly with
magnetic-block all-ones and 3 on all-aligned states. Diagonal pair
P3_i²=3 P3_i; each offdiagonal pair uses P3_i P3_j+P3_j P3_i.
Construct reflection-symmetric coefficient mask via integer dyadic
denominator 2^24 and exact q_d normalization; for each superdiagonal
choose the final orbit number as the remaining required integer
(which is divisible by its orbit size). Integer matrix is M9*D,
M9=9 M(A), D=2^24. Verify exact q_d=1, symmetry and M9*D annihilates
the explicit dimer ground frame g from prior local construction.
Add a dyadic positive lift 20/2^(n/2) * gg^T in units of M9, then
subtract reserve μ=1/8192 identity. Lift acts only on span(g); since
M annihilates g, proving lifted PSD establishes PSD on complement,
then full original PSD. No assumed numerical eigenvalues or kernel
dimension needed beyond checked g annihilation.

Floating Cholesky proposes factor V, rounded to integers with
denominator Q=2^24. Verify exact int64 V V^T, with arbitrary-precision
squared row norms first: every product fits int64 and Cauchy bounds
all absolute partial sums by max squared row norm <2^62. Calculate
exact integer residual between scaled matrix minus μ and V V^T,
and check maximal absolute row sum <= μ Q². Therefore M9+lift
>=0 by exact spectral norm row bound. Intermediate coefficient and
matrix products bounded, no unverified float used in acceptance.
Initial conservative max-entry-squared-times-dimension check
overrejected n12; replaced with the sharper exact row norm check
(the original rejection log retained).

## New certified bounds

|Window n|k|Projector gap alpha|Physical J1=1 gap lower|Even rings|
|---|---|---|---|---|
|10|8|1162127/8388608|3486381/33554432 = .10390225052833557|N>=16|
|12|10|76269/524288|228807/2097152 = .10910367965698242|N>=20|

Both strict PSD witnesses passed exact integer residual.
n10 increases credited .078 by 33.2%; n12 by 39.9%, an additional
5.0% vs n10. This is strongest lower in our own MG research; no
claim of global optimality. For N=12 retain prior coarse .079384;
N=14 retain credited .078, N=16/18 use n10, N>=20 use n12.
All even thermodynamic liminf >=.10910367965698. Previously certified
singlet/triplet limsup <=1/4 remains. Thus universal and each sector
gap above ground in [.10910368,.25] asymptotically; no sector ordering
conclusion. Bounds are excitation energies not per-site.

## Proposal screens and failures

Numerical cutting-plane LP over exact integer pair matrices uses
lowest-eigenvector test inequalities with target positive margin.
n10 163 iterations gave alphaRaw=.138540, rounded repaired strict
alpha=.138536. n12 first 240 iterations gave repaired alpha=.128265,
generalized tightening .133996 (dominated, not a result). A feasible
logdet central path from the padded exact n10 mask (add commuting
q_d=1 terms and small diagonal) found alpha=.148125 over 400
iterations. Numerical generalized-eigenvalue tightening with
positive margin selected .145471637, rounding and exact matrix
check yielded exact .14547157. The initial overly conservative
integer bound rejection and all numerical screen logs retained;
none of these numerical proposals alone is considered proof.

## Reproduction

Extract prior lts_mg_spin_gap archive to sibling directory as above.
Run:
  python split_verify.py split10_exact.json
  python split_verify.py split12_exact.json
Both regenerate exact masks and operator matrices; no network required.
Numerical search reproducible with:
  python split_opt.py 10 .0004 180 split10_proposal_new.json
  python split_opt.py 12 .0006 240 split12_proposal_new.json
  python barrier.py 12 split10_exact.json split12_barrier_new.json
  python tighten.py split12_barrier_new.json split12_tight_new.json
Numerical proposal logs are supporting history, exact witnesses frozen.
No external submissions or repository edits.

# Sharper rigorous dimer-phase excitation gaps from low-triplet projectors

Research-only follow-up, not a new phase-boundary claim or ground-energy
submission. All excitation energies in spin-half convention, dimer coupling
one. Dependency: previous archive lts_shastry_rigorous_spin_gap.tar.gz
SHA256 4997a49fe7d8b6a6af0b78766dfe02c4664b832c81226daf664cffe8e30821a7
and independent audit SHA256 bcfc6278a54f0a72d8a7ce89860804c66cf281cbca91db80e001def50f41dc70.
Extract previous archive to sibling directory lts_shastry_overlap_new
and fetch original source.py using its source pin and SHA. No external
source/witness redistributed. The credited phase-boundary lower
a=13045587/20000000 is from magnusbjorklof, LTS #324850. We do not claim
an improved phase boundary.

## New local inequalities

Let D count triplet dimers globally, D_p count triplets in the source 9-dimer
patch. Let P_k be the exact orthogonal projector onto D_p=k; P_{2,even}
on D_p=2 and local total spin0 or2. We retain the credited C(a) operator
and same shift data/rounding margin, changing the PSD test to prove two
new independent local operator inequalities:

C(a)+ηD_p >= β(P1+2P2), η=1/8, β=21/128,
C(a)+ηD_p >= β1 P1+2β2 P_{2,even}, η=1/8, β1=89/512, β2=189/1024.

The nine dimer product eigenbases are orthogonal. Each singlet is (|01>−|10>),
each m=0 triplet is (|01>+|10>), m=±1 are |00>,|11>. Unnormalized
integer vectors have known norms. In M=0 the all-spin projector uses
9 P1 and 108 P2 product vectors. For the spin-selected projector,
each pair's local S=0 vector is the combination of m=(1,−1),(0,0),(−1,1)
with coefficients (2,−1,2) in these unnormalized products, and local S=2
uses (1,1,1), with norm²1536 and768 respectively; these are the exact
Clebsch–Gordan coefficients after undoing the m=0 norm sqrt2. All remaining
dimers are singlets. Their orthogonality and fixed M=0 follow product-wise.
A full invariant projector is determined by its M=0 block because all
total spins of an even 18-spin cluster are integers and the true target
operator is SU(2) invariant. The source shift rounding proof is retained.

The source orbit Gram metric has diagonal orbit sizes sz; each exact
projector covector is the signed sum of its components over an orbit,
computed with source orbit map, character and stabilizer. Add ηD_p as
original I+swap terms with exact integer coefficient η*UNIT/2, then
subtract each positive rank-one weighted projector using exact
β*k*UNIT/norm². All coefficient divisions verified integer, modified
matrices symmetric exactly. Existing exact vacuum lift remains; added
terms vanish on the vacuum. The credited dyadic Cholesky Gram residual
checks the modified operator, with all original tolerances including
basis-change roundoff. Numerical generalized-eigenvalue screens informed
choices only and do not certify anything.

## Global gap bound, including high coupling

From prior certificate H'(g)>=c(g)D for 0<=g<=a, with
c(g)=1−g/a+gδ/6 and δ=2^-27. Source patch averaging counts 3/2 as
many dimer copies per triangle copy; shifting local projectors by global
symmetries preserves the number of triplets and total spin. New reserve
inequality after averaging gives

H'(g) >= (1−g/a−3gη/2)D + g sum_p Q_p/t,

where t is triangle coverage, Q=β(P1+2P2) or spin-selected variant above.
The RHS commutes with global D and total spin. In D=1 or2 all patches
contain <=2 triplets, so all-spin Q is exactly βD_p when restricted to
these sectors. In global D=2 with total spin S=0 or2, any patch with both
triplets has local total spin S (all outside singlets); a patch with just
one triplet satisfies P1. Thus spin-selected Q >= min(β1,β2)D_p in global
competing sectors D=2, and also D=1 for the universal gap. For greater D
only use Q>=0. The spin-selected proof has K=2 for competing S=0 orthogonal
to vacuum, or S>=2, and K=1 for universal/spin1 sectors. We require D>=m
where m=2 for competing sectors, m=1 otherwise. If S>2, D=2 is absent,
which only strengthens the bound.

A convex combination of this operator inequality and the prior
cD inequality with new reserve weight w in [0,1] gives a lower bound
for all D≥m (D need not commute with H):

L_m(g,w)=min(m[c+w q],(K+1)[c−w r]),
q=g(3(β−η)/2−δ/6), r=g(3η/2+δ/6).

We use β=min β1,β2 for spin-selected and β from all-spin proof.
For q>0,r>0 maximize the minimum of two affine functions by choosing
w=min(1,(K+1−m)c/(m q+(K+1)r)). The optimized result is
min(m(c+q), m(K+1)c(q+r)/(m q+(K+1)r)).
At g=0 use continuity, yielding m. At this w, c−wr≥0, so D≥K+1
multiplication is safe. This explains why gain persists even near
the phase endpoint where a fixed w=1 would fail. Each piece of
the optimized lower is affine in g. Take maximum over independently
valid proofs (also old cD) for each spin sector. band.py computes
all comparisons as exact rational fractions. The same exact Bloch upper
trials from previous archive are used. A strict affine comparison at both
endpoints certifies all intermediate couplings; at the end of the range
no conclusion about actual crossing/phase change is implied.

## Numerical screens, verified certificates, and results

All-spin η=1/16 allows approximate β_max=.0966031; η=1/8 allows
.1653713; η=3/16 allows .2313513. K3 η=1/8 allows .1571372,
a smaller gain; additional projectors add constraints. Spin-selected
η=1/8 separate β1_max=.174587907, β2_max=.187921950. Chosen dyadic targets
below these limits; exact PSD tests **both PASS all 8 blocks**, 75.66s and
74.47s respectively, under 2GiB address limit and 590s timeout. Screen logs
include nonselected η and higher projector counts; no numeric max claimed.

The strictly-ordered triplet region is now [0,103591/250000]=[0,.414364],
from exact piecewise-affine competing-sector lower vs previously verified
spin1 trial upper. This extends [.0,.384018] in previous certificate.
At g=.4, spin1 upper .80549515 < spin0/S>=2 lower .83212537. At .65,
universal gap lower increases from .00349443919 to .00415376733 (18.9%),
competing spin0/S>=2 lower from .00698887839 to .00771086994 (10.3%).
All exact rational endpoints in band.json. At endpoint a the tiny previous
universal gap lower 8.09976644814e-10 improves to 9.62802423004e-10.
These are finite compatible periodic and thermodynamic liminf/limsup
bounds as in previous certificate; no phase boundary conclusion.

## Reproduction
From this directory with prior sibling archive and pinned source.py:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u reserve.py verify 1/8 21/128
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u reserve_spin.py verify 1/8 89/512 189/1024
  python band.py
NumPy/SciPy. Both verification paths use source exact arithmetic PSD and
not floating eigenvalues as evidence. Numeric screen commands:
  python reserve.py screen 1/16
  python reserve.py screen 1/8
  python reserve.py screen 3/16
  python reserve_k.py screen 1/8 unused 3
  python reserve_spin.py screen 1/8
  python reserve_spin.py screen 3/16
No external repo changes or submissions.

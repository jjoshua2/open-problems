# Dressed spinons: strict smaller MG thermodynamic excitation upper

Research-only Majumdar–Ghosh chain, J1=1,J2=1/2, spin one-half, periodic
even N; H'=H+3N/8=(3/4) sum triple maximal-spin projectors. Established
two dimer ground states and positive gap credited to MG/AKLT, see
prior lts_mg_quantitative_gap.tar.gz SHA256
4b4983546b3b29d5dfd3edde77043265a631039f1db352a213030dcba5905011.
Our later exact split-mask lower
lts_mg_larger_split_gap.tar.gz SHA256
b22797b8f14b1d2735853c4547390026adefc979f49070d2f0622b9b911e6d52
is 228807/2097152=.10910367965698 for all even N>=20.
The model .5 is off-board, between actual QMBL frustrated chain .4/.6.
All energies are gaps, not per-site or Pauli storage.

The spinon/valence-bond variational framework is well-established:
Shastry–Sutherland and Lavarélo/Roux arXiv:1407.3062
https://arxiv.org/abs/1407.3062 ; also Hafez-Torbati/Uhrig
https://arxiv.org/abs/1612.07817 treats systematic pair processes.
Our prior exact independent bare two-wall upper 1/4 recovered the
familiar 1/8 per spinon. Here we independently certify a lower
variational upper by local dressing. No claim of exhaustive prior
variational comparison or new underlying spinon concept.

## Local spinor dressing

On an odd window of w sites situated at even x, put a local spinor by
leaving one unpaired spin with every other site in an oriented singlet
(pair indices increasing). Enumerate all noncrossing perfect matchings
to the left/right of an unmatched even-position spin; arches may not
enclose it. This gives 1,2,5,14,42 configurations for w=1,3,5,7,9
(the binomial difference). Completeness unnecessary for a variational
bound: every configuration is exactly a spin-1/2 doublet with free spin
index, all other factors singlet. Superpositions with same coefficients
for free up/down preserve the entire doublet exactly. Exterior left
dimers follow pattern A, exterior right pattern B (shift by one). The
opposite transition is obtained by translating physical sites by one
and has identical matrix elements. No excitations outside these
finite local windows other than the required domain change.

Translate this single-wall doublet by steps of two. For any pair
of local configurations a,b, define g_ab(s) = normalized overlap at
relative translation 2s and h_ab(s) = normalized H' matrix element
for local triples. The common finite odd interval includes both windows
plus boundary dimers, thus all far exterior contractions cancel.
All overlaps calculated via exact valence-bond transition graph:
each singlet enforces opposite bits, directed sign according to
first bit; each graph component has one free binary bit unless
endpoint spin fixed. Sum the allowed assignments exactly, divide
by 2^number_of_singlets. For H' use P_{3/2}=(1/6)Σ_{π∈S3} U_π,
so physical H' term is (1/8)Σ permutations of triple spins.
Apply each to ket pairs/free spin, sorting pairs with appropriate
sign. Any triple containing a full singlet in bra or ket vanishes.
Only starts within two sites of ket window can contribute. If bra
window sufficiently far from ket, it contains a full undressed dimer
on every active ket triple, so h_ab(s)=0 past finite cutoff.

For overlap tail, beyond disjoint dressing windows, an undressed strip
of mismatched alternating dimers joins the two boundary windows.
The transition graph in the strip is a single alternating path;
lengthening it by two sites inserts two singlet tensors with
epsilon²/2=−I/2 in its free-spin transfer. Thus exactly
g_ab(s+sign(s)) = −g_ab(s)/2 for sufficiently large |s|, including
zero cases. This is an identity of overlap contractions, not a
fit to a numerical curve. Choose cutoff S=floor(w/2)+3, which
ensures disjoint windows with padding. Check h=0 and two exact
successive overlap recurrences at both tails for every a,b;
for w9 this is 3612 direct tail checks. Also verify representative
opposite-shift Hermitian identities. Translation orientation and signs
are fixed, yielding real Bloch character (-1)^s. The weighted
overlap tail from beyond each cutoff is geometric ratio +1/2,
hence equals that cutoff weighted overlap itself. Therefore summing
all s is exactly finite central sum plus one extra copy of each
endpoint Gram contribution. No truncation or floating tail.

For each fixed coefficient vector v, form localized finite wavepacket
of wall shifts i=0..M−1 with amplitudes (-1)^i, shared dressing
coefficients v. Its norm and H expectation per shift converge as
M→∞ to v^T G v and v^T H v, where G=sum_s (-1)^s g(s), H similarly.
By absolute geometric convergence (H finite support), factors
(1-|s|/M)_+ tend to one and the sums converge rigorously.
Numerical generalized eig proposals in positive Gram subspace,
rounded to integer seed v; exact rational denominator v^T G v>0 and
energy v^T H v/(v^T G v) certify the proposed variational upper.
No claim of exact spectrum or solver optimality.

## Two-wall spin0/1, and removal of ground component

For each fixed M and w place two such wavepackets with opposite
domain transitions far apart in even periodic chain, with all left/right
dressing windows disjoint and at least one common full singlet between
(and around exterior); relative separation can grow without changing
individual packet shapes. The contraction of common dimer products
splits into the two individual overlap tensors (each SU(2)-invariant
intertwiner of spin-1/2 doublets, therefore scalar identity), and local
H' terms split additively into the two disjoint wall regions. Thus
coupling the two free spinors to exact total S=0 or1 preserves the
product Gram and gives energy equal to sum of two individual packet
energies. This is exact for separated finite packets, not noninteracting
approximation. direct_check.py tests 40 independent single-wall bit-basis
matrix elements of full triple action, and 20 independent *dressed*
two-wall direct bit-basis checks across S=0/1 verifying this factorization.
All PASS, separate from valence-graph algorithm used to contract G,H.

Spin1 is automatically orthogonal to the two singlet vacua. For S0,
subtract projection onto their exact span as in prior proof; each
vacuum overlap decays geometrically with one mismatch strip length
(inside or outside) by the same alternating-singlet transfer (-1/2).
For fixed packet size and dressing width, finite coefficient sum and
norm independent of separation give vanishing removed norm as both
strip lengths tend to infinity. Vacua Gram offdiag goes to zero,
H' expectation unchanged. First N→∞ over all sufficiently large even
rings for fixed M; then M→∞. Hence each sector limsup <=2 v^THv/v^TGv,
valid for all even sequences, not just selected finite ring sizes.
Does NOT show actual singlet/triplet ordering or bound at finite N
without explicit norm correction.

## Results, nonwins, replay

Bare correlated relative-separation translation basis (wall_bloch.py)
pilot gave R10 triplet .277819 and singlet .287320 at phase0,
both worse than .25 separated limit. Phase1 was worse (1.0).
Retained seeds, logs and exact replay; earlier elapsed-log variable
shadow was corrected, no energy difference.

Dressed upper exact fractions (two walls):
w=1,3: 1/4, calibration; w5 4699596955677400516/20046433642721750645
=.23443556292536258; w7 2093651221887086884241/8949739934898527477194
=.2339343083839927; w9 **928990584739554343499/3972024976267634477907
=.23388336938719165** (6.45% tighter than previous .25).
w7→w9 smaller gain, no need pursue tiny larger-window retuning.
Thus combined previously certified MG interval
[228807/2097152, 928990584739554343499/3972024976267634477907]
for universal and S0/S1 thermodynamic gaps, no sector crossing.

Replay:
  python dressed.py verify dressed_trials.json
  python direct_check.py
  python wall_bloch.py verify pilot.json
All rational contractions and seed Rayleigh checks exact, floating eig
only proposed integer vectors. No external edits or submission.

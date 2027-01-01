# Exact local oriented-triangle PSD certificate for the sharp nearest-shell signed Hessian (source-only)
Independent local algebra direction, 2027-01-01. No target matrix, catalogue, physical energy, graph-ball development or numerical experiment. This is a new local certificate for the known ideal signed-shell factor5/3 (10 p0 onsite), with abstract local face incidence assumptions; not a claim that arbitrary near-triangular configurations already satisfy those assumptions. Prior signed patch 83386d8b566f4f8d9d2bac888429402016d76e5dfac6d3f7950f7b0669a07224, weighted Taylor7c1bdecc703492f1b99138d48ad9d3ee016a096bcc57b3d3c7a26f9865006f91, six-neighbor local occupancy/angular compatibility56cb77495a8632c4e4d5f45495ab824a1799737d9beb25c5472575188a04264b. Distinct from adjacent-star geometric transfer.

## 1. The local oriented equilateral face matrix
Use reference A=(0,0), B=(1,0), C=(1/2,√3/2) in CCW order, dimensionless H_e=3u_e u_e^T−I, u_e unit edge (sign irrelevant), J=[[0,−1],[1,0]] (positive π/2 rotation). For each vertex v of face F let n_{Fv} unit inward angle bisector, toward triangle interior, and D_{Fv}=(13/12)I+(1/6)n_{Fv}n_{Fv}^T. Define symmetric real6×6 block matrix L_F with diagonal D_{Fv}; for a CCW directed triangle edge v→w set L_{vw}=H_{vw}/2−(√3/6)J and L_{wv}=L_{vw}^T=H_{vw}/2+(√3/6)J. The face quadratic is Σ_v b_v^T D_{Fv}b_v + Σ_{edges CCW v→w} b_v^T H_{vw}b_w −(√3/3)Σ_{edges CCW} b_v^T J b_w. No factor of two omitted: the cross block occurs twice in the symmetric quadratic. Reversing face orientation would reverse skew sign; actual use always CCW in common physical plane. Under any orientation-preserving rotation of face, H,D transform by same rotation and J remains invariant; under relabeling cyclic vertices same quadratic.

For A,B,C, the exact blocks are:
D_A=1/24[[29,√3],[√3,27]], D_B=1/24[[29,−√3],[−√3,27]], D_C=1/24[[26,0],[0,30]].
L_AB=[[1,√3/6],[−√3/6,−1/2]].
L_AC=1/24[[-3,5√3],[13√3,15]] (reverse CCW C→A).
L_BC=1/24[[-3,−5√3],[−13√3,15]].
Other cross blocks transpose. These follow directly from edge directions (1,0),(1/2,√3/2),(−1/2,√3/2) and inward bisectors (√3/2,1/2),(−√3/2,1/2),(0,−1).

Let T=diag(1,√3,1,√3,1,√3) and M=24 T^T L_F T. Exact integer congruence matrix:
```
29   3   24   12   -3   15
 3  81  -12  -36   39   45
24 -12   29   -3   -3  -15
12 -36   -3   81  -39   45
-3  39   -3  -39   26    0
15  45  -15   45    0   90
```
The three exact rational null vectors are v1=(0,1,0,1,0,-1), v2=(-3,1,3,-1,-3,1), v3=(-3,-1,3,1,3,1). They are physical stripe restrictions after congruence, i.e. equal displacement on one edge, opposite at the other vertex, vector direction perpendicular to the equal-sign edge (normalization immaterial). Direct multiplication Mv_k=0 for all 18 scalar entries (also checked by independent elementary JS integer multiplication), no eigensolver. Independence: take A−B vector difference of a linear combination. v1 gives zero; v2=(-6,2), v3=(-6,-2), independent, so their coefficients vanish and then v1 coefficient zero. Thus rank(M)≤3. The leading principal 3×3 C=[[29,3,24],[3,81,-12],[24,-12,29]] has leading minors 29,2340,15300 all positive (det=29(2349−144)−3(87+288)+24(−36−1944)=15300). C positive definite, rank(M)≥3. Therefore rank exactly3 and Schur complement of C zero: congruence block-eliminate M to diag(C, M22−M21 C^-1 M12), and rank additivity forces lower block zero. Thus M and L_F PSD, rank3, exactly the stripe null subspace. This is elementary exact certificate, independent of numerical optimization. It is **not** the naive isolated-triangle signed-Hessian bound: the crucial new antisymmetric oriented-edge term cancels only after assembly of two opposite face incidences.

## 2. Ideal sharp assembly, local conditions only
Consider an abstract periodic graph of actual lifted points with exact unit-length edges (scale a), selected CCW equilateral triangular faces, each edge in precisely two different face lifts with opposite traversal orientations, each vertex incident to its six local faces with inward bisectors separated by π/3 and six incident shell edge directions likewise. These are local face-incidence hypotheses, not inferred here for arbitrary configurations. Assign periodic physical vector displacement b_i; summations over one period of edge/face/vertex orbits count each lifted incidence with multiplicity even for repeated labels; faces and edges formed from distinct physical lifts, own-image edge equal displacement permitted.
For any such vertex, Σ_e incident H_e=3 I since six unit directions sum outer products3I and subtract6I, and Σ_F incident D_{Fi}=6·13/12 I+(1/6)·3I=7I. Summing local face PSD quadratic over all CCW face orbits, each physical edge cross block symmetric part H_e appears exactly twice in local half blocks, so face cross term total 2 b_i^T H_e b_j and oriented skew terms cancel exactly because edge traversals opposite. Hence
```
0 ≤ Σ_F b_F^T L_F b_F
  = 7 Σ_i |b_i|² + 2 Σ_e b_i^T H_e b_j
  = 10 Σ_i |b_i|² − Σ_e (b_i−b_j)^T H_e (b_i−b_j).
```
All unordered edge sums with translation orbit multiplicity. Multiply by p0=a^-3 and divide by N for original physical nearest-shell Q_H and mean onsite norm. Thus Q_H≤10p0 overline|b|²=(5/3)(6p0)overline|b|² on any graph satisfying these local exact incidence conditions. Standard ideal stripe displacements attain equality where periodic compatible: every local face in its stripe null type, proving sharpness on ideal triangular graph. No globally assigned lattice coordinate/stars or connected graph development needed for the algebra; local CCW orientations and paired edge faces suffice. Own-image equal vectors cause no conflicting term: onsite/cross orbit accounting still exact and in physical signed form difference zero. 
This supplies a concrete local PSD tool for future soft-face construction, not proof of global topology or actual near-star coverage. All mathematical claims require independent proof review before use. No target/finite coefficient, phase, long-range order, or full force descent claim.

---
title: Fixed-sector cluster-cover entropy bound
origin: ours
models: Hubbard, method
status: checked
checked_how: independent audit in cluster_cover_entropy_independent_audit.md, plus 226 exact checks on small cells
carries_to: tJ, HubbardHolstein
carry_tried: partly
added: 2026-12-25, header added by the index on 2026-12-28
---

# Fixed-sector cluster-cover entropy certificates

## Reusable theorem

Let the finite Hilbert space have additive commuting integer charges Q_a. Let P be a partition of all sites into disjoint finite clusters (single sites are valid). On each cluster c choose an even Hermitian A_c commuting with each cluster charge. A_c may contain mutually noncommuting interactions within c. Form A_P=sum_c A_c, and on the exact global fixed-charge sector q define Z_P(q)=Tr_q exp(A_P). All statements require the chosen sector to be nonempty and all local coefficients and exponentials finite.

For any density operator rho supported in that sector, positivity of quantum relative entropy against exp(A_P)/Z_P(q) gives
```
S(rho) <= log Z_P(q) - Tr(rho A_P).
P_c(x) = sum_{q_c} x^q_c * Tr_{q_c} exp(A_c).
Z_P(q) = [x^q] product_c P_c(x).
```
For fermions, even disjoint-support operators commute and an ordered fermionic mode permutation identifies the disjoint cluster Fock bases. The trace is then a direct sum over charge assignments. The canonical coefficient is crucial: it does not assume a product trial density, grand-canonical equivalence, or spatial symmetry.

For nonnegative partition weights alpha_P summing to one, average the inequalities, using the same rho for every P. If an observable O_e is present with common coefficient lambda in each covering partition and its total inclusion weight is gamma, its term is -gamma lambda <O_e>. For nonuniform loads retain individual coefficients: uniform replacement is invalid. Monomers must be included. Positive fugacity z gives the rigorous coefficient upper
```
log Z_P(q) <= sum_c log P_c(z) - log(z^q),
```
with any positive z and directed arithmetic; optimizing a finite rational z grid is legitimate. No need to replace exact coefficients where computationally cheap. For multiple charges use multivariate coefficient extraction (a Laurent polynomial for signed integer charges, or shift the local exponents by known constants); fixing each species is strictly a different constraint from fixing total particle number alone. At zero probe, the coefficient is the exact sector dimension. Paired local interactions that do not commute with site occupations may nevertheless conserve total pair charges and can be exponentiated sector by sector.

## Energy-to-observable feedback

For T>=0 in a common set of units, an equilibrium Gibbs state (or a state with independently certified F=E-TS<=U in its constrained sector) and entropy upper s imply E <= U+Ts. A pure trial alone supplies this free-energy upper for the equilibrium state, not for arbitrary nonequilibrium states. Combine this with certified same-sector lower witnesses for H+delta O and joint linear inequalities. If the entropy relation is affine s <= A+bE+cC and 1-Tb>0, the exact joint constraint is E <= (U+TA+TcC)/(1-Tb). Drop unusable anchors rather than reverse their denominator sign. This prevents spending the same entropy reserve twice. A physical-state exclusion needs an observable witness or constrained-state bound, not merely the global energy interval.

## Verified transfers

- Repulsive square Hubbard TDL: same-reference four-state occupation entropy plus a hopping-matched two-site Golden--Thompson trace; 118 of 132 positive-temperature points improve the local pair witnesses against both relevant comparators, 80 double-occupation caps improve and 69 mixed coherence refinements; six T points across 22 actual models. T0 controls agree. For provenance see commit 57c0728f6b48ea2df7d746f08f9ac14030edda65, independent report 4c41baa4012f1aae6a9c35ae0a728cf17bd228b4. Local, not long-range order.
- Actual finite 8x8 canonical spinless t-V: exact dimer polynomial 1+2 cosh(lambda)x+e^mu x^2 and monomer (1+x). Independently checked 111 rows (108 positive T), 56 stronger ordinary negativity, 12 newly positive; 13 stronger finite staggered/strong-amplitude witnesses, five rescued; 65/102 stronger lower/upper local occupancy constraints. Tested sufficient positive negativity T ranges V1 .09->.11, V2 .44->.48, V4 .243->.4; higher-temperature nonwins retained. Author checker d0062af678f085578670ad97aaf0f5ca367c918b and independent audit c9bdc70c25d1bebb5286ec04fa43404dc80eef86.
- Actual finite 32-site chain: different coordination and matching fractions, 42 independent rows (39 positive T), 18 strict positive local negativity including five rescued; 33 strict local staggered nearest-neighbor bounds including 19 positive. All attempted finite global order witnesses failed. Independent audit 4c691299d9e25cfec5f240170faf6a1dc6459e98 and exact source ce8888fcc0b1fc20e160782408f3dd6480252200. Trial upper energies are admissible but above nominal ED.
- Independent new holdout replay `cluster_cover_entropy_checks.js`: five-cycle with all five maximum matchings (edge load 2/5 including monomers), seven-site open chain with two alternate matchings (load 1/2), and the five-cycle with two conserved fermion species. Direct exterior-bit action uses integer-scaled exp hopping factors with r=e^lambda=2, e^mu=3 for spinless, and r=2,w=1 for each species in the spinful control. Compare trace in every sector against exact polynomial DP; 226 checks, three planted missing-monomer/matching faults detected. Odd-cycle fixed2 spinless Z=69/4 and fixed(2,1) two-species Z=159/2. These calibrate the algebra, not the sign of kinetic energy on an odd cycle.

## Stronger follow-on hypothesis (not yet a registered result)

For spinful Hubbard, q=(a,b,b,c)>0, choose local A=log(q tensor q)+lambda L, so total trace can be computed in conserved (N_up,N_down) sectors rather than only bounded with Golden--Thompson. By direct two-site basis decomposition the candidate coefficient table is:
- (0,0): a^2; (1,0),(0,1): 2ab cosh lambda; (2,0),(0,2): b^2.
- (2,1),(1,2): 2bc cosh lambda; (2,2): c^2.
- (1,1): ac+b^2+2b sqrt(ac) cosh(sqrt((log(ac/b^2)/2)^2+4 lambda^2)).

At lambda=0 the product reference polynomial must be recovered; at ac=b^2 the spin-independent block factorization must be recovered. Check all direct CAR sector matrices, use exact rational directed log/sqrt/cosh, and compare against the stronger existing matching and occupation entropy bounds at the same model and T. Do not assert any new improvement until independent check. The canonical fugacity bound can remove midpoint q choice by optimizing z,w as unnormalized charge reference diag(1,z,z,wz^2). Account for any site weights in the entropy expectation exactly. A calculation with uncontrolled transcendental rounding is a screen, not a certificate.

No claim of superconductivity, actual critical temperature, grand-canonical extrapolation, or novel theorem priority. The contribution is a reusable certified workflow and demonstrated cross-family transfer, with negative controls retained.


## Verified spinful follow-on (2026-12-25)

The immediately preceding hypothesis is preserved as the preregistered candidate; its finite-cluster formula and directed thermodynamic application have now independently passed. [Exact proof](../../research/certified-hubbard-canonical-dimer-entropy/README.md) · [independent audit](../../research/certified-hubbard-canonical-dimer-entropy/INDEPENDENT_AUDIT.md) `59ca5abd34b62b6892237570dbb135c3986de87a`. In the normalized-by-fixed-count parametrization a=b=1,c=w, A_C=η(D_i+D_j)+λL with η=log w, and P(x,y)=1+2cosh λ(x+y)+(x²+y²)+Bxy+2w cosh λ(x²y+xy²)+w²x²y², where B=w+1+2√w cosh√(η²/4+4λ²). Four matching partitions yield s≤(1/2)log P(z,z)−n log z−ηd−λKplus/(4N). After Gibbs feedback and 1−λT/4>0, exact affine entropy bound on d; skip unsafe denominators and use pointwise minimum with prior independent caps. No canonical/GC equality used. All1001 rational references, 3398 envelope checks, exact CAR/geometry and full154 rows independently reproduce. 114/132 strict P vs prior GT, 48 D-upper,27 D-lower,64 mixed gains; 69 positive mixed unchanged as a class and no actual P positive bounds. T0 unchanged; explicit actual square compatible TDL scope, no new energy or phase. This verifies the follow-on in its tested model and density/temperature domain, not automatic universal optimality.

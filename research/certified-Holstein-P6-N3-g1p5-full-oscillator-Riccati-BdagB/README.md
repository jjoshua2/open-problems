# P6 spinless N3 Holstein full oscillator physical Riccati/B†B lower — author material PASS
Prelock f23a453a9b1de443b5f27e448c4562e72f0009be. Actual source Holstein/chain_6_P_f3_w1_g1.5 331226c334a704341beebb4e10f3acb8eef4ec42, fixed3 spinless periodic6, t=ω=1,g3/2, unshifted density no phonon zero point, total t, source centered convention conversion inherited exact. Prior independently audited full oscillator lower−8.584636000000 (registry SHA93f8f73335882f96daae1c6da5f7d65f3971964d, prior independent7a94ea0f38aeae349c97c394ab62b5179ee047b8), latest strong finite M16 feasible U−8.584287186261 from exact finite eigenminimum author cd095d1a413ebf149eec10cd306e6307ffab67d0. Current full width .000348813739. Fixed capM16, no rank scan. One prelocked stricter full-domain proof, not transfer of finite Ritz lower.

## Infinite exterior improvement and exact P/Q correction
Inherited full physical form and all-mode positive row geometry: phonon sign gauge makes coupling −g n_i(b_i+b_i†), periodic odd N3 CAR hopping all −1, exact degree row gives H_e≥−4I. Total oscillator rank r, H_rr≥(r−4)I, creation B_r−g Σoccupied b_i†, ||B_r||²≤(27/4)(r+1) by unitary rotation to one normalized mode, all six modes/full infinite support. Let E_top=−8.584287186261 numeric anchor (need only L≤E_top for proof, can use any anchor satisfying inequalities independently of its status as variational upper), leave old linear d_r=r−5 for r≥40. Exact rank40 check (1−E_top)4(40−4)≥27(41), ratio (r+1)/(r−4) decreasing for all r≥40, guarantees all infinite onward. Backward r39…17 with directed floor at scale10^12:
d_r≤r−4−E_top−(27/4)(r+1)/d_{r+1}.
All23 reserves strictly positive and integer margins checked, d17=13.072254965303 (prior12). For each Q rank pair use Cauchy completion 2Re<x_{r+1},B_r x_r>≥−d_{r+1}||x_{r+1}||²−||B_r x_r||²/d_{r+1}; incoming reserves cancel for each rank>17, leaving ≥d17 ||x17||² for Q(H−E_top)Q. Valid all finite-support vectors, extends by oscillator number-form relative boundedness and form core. For L≤E_top same exterior holds. Complete P/Q boundary directly:
2Re<ψ17,B16 ψ16>+d17||ψ17||²≥−||B16 ψ16||²/d17.
Thus H−L≥0 if actual full finite P(H−L)P−B16†B16/d17≥0, only correction rank16, no physical oscillator cutoff lower assumed.

Unlike old scalar norm penalty, retain exact B†B matrix. With fixed electron mask and positive factorial-gauge q coordinates (physical amplitude q/√Πn!), (B16†B16 q)_n=(9/4) Σ_{i,j occupied}(n_i+δij) q(n+e_j−e_i). Terms with coefficient zero omitted only algebraically; diagonal Σ(n_i+1), all same-mask occupied-phonon transfers i≠j. Physical normalized offdiag amplitude (9/4)√(n_i(n_j+1)); matrix nonnegative entries, subtracting it preserves symmetric nonpositive offdiagonal. Exact q-coordinate row ratio numerator 2D hv−9S sum, denominator4D q, D=d17×S, S=10^12, hv=2r q−2Σhop q'−3Σoccupied(n_i q_down+q_up), top sum only on rank16. Entire 1,492,260 physical rank≤16 states represented by125,847 D6 orbit rows, no momentum or spin subspace restriction. Top34,200 orbit/406,980 expanded cells, 1,860,480 directed physical transfer terms (diagonal also included). Positive diagonal congruence row sums certifies full finite **effective** H−L PSD, above infinite completion then full-domain lower, not finite Ritz lower. Every orbit row and expanded multiplicity included.

## Matched controls and one fixed numerical proposal
Old q scalar D17=12 exact row floor−8.584635635399 reproduces existing lower; new unshifted optimum q scalar gives −18.146787186262, new Riccati/B†B matrix without reoptimization−17.493387952707, all34,200 top orbit/406,980 expanded rows fail old floor in both. Thus improved finite energy q alone is an explicit nonwin for full physical lower (not impossibility of better proof). One fixed1200 positive shifted power iteration at shift22 on exact-effective-matrix floating representation, starting new finite q, original finite cap unchanged; all positive diagonal shift and nonnegative offdiag, normalized max1 each iteration, integer q rounded at1e32 ×sqrt factorial. No restart/scan/tuning, floating proposal no proof premise. Full exact final row minimum and positivity prove all irrespective solver convergence. New effective q physical unshifted upper−8.584045493801 is worse; DO NOT replace existing stronger finite U.

## Material result
New author certified full physical L−8.584533931550, all125847 and1492260 expanded rows pass old floor and prelocked target−8.584548796565. Strict gain .000102068450 t over active old floor, unchanged U−8.584287186261 gives physical width .000246745289 t, 29.26% closure (≥25% PASS). No 1e−12 physical ground precision from finite interval; physical full-domain scope explicit. Existing VMC and GFMC comparators unchanged, no exact record/statistical claim, actual spinless fixed N only, no physical gap/phase/TDL. Keep prior independently qualified floor until peer; current author candidate stronger if reviewed.

## Frozen reproduction
- verify.cjs b5ee78d9993d90e313aff0ad5eaca868d0b1a287
- proposal.cjs 7747bd7b3a4025eb06549aa92e748da8df28bda2
- controls.cjs 802fe6e6c355034491142b525896a10cb3aea039
- receipt.json f175918577ed53b780f6e1434dfa42626313dac6
- new-lower-q-manifest.json a4efa60cb3478fd657e207afcd2495f5888b6c4f
- official-source.json 331226c334a704341beebb4e10f3acb8eef4ec42
New positive lower-proof q chunks (copy exact bytes as SHA.json):
- 175c60d44a7f1c556522376de9cc800c99b9bfb4 start0 count10000
- ecda6901c58bca26369948dacb14c9303acc5e9b start10000 count10000
- af7e34e5278c0c1f13a7ea424984bee5d0bbdb40 start20000 count10000
- 31f1f02ed60187193ad45227e83c57d1225968e9 start30000 count10000
- 0a334ba88b6c561e1520a3451f7ba08f757b4620 start40000 count10000
- 880438d8ea2ce9a221095311e003e680e32015b3 start50000 count10000
- 80d41603c45f0394653e5423a2c8057d55825ebf start60000 count10000
- 67397d522900669743824dfac196b175eef89e79 start70000 count10000
- 73e12ae9272e174e7eade957d0d0d149453b899f start80000 count10000
- 62d9141180a9d5772ab7bb17dcccff0052fac558 start90000 count10000
- e5866a90a8b63ebc4d7349acaece3970dc43ad87 start100000 count10000
- 25def1463e30561c7bad91423822d3a455805ac9 start110000 count10000
- 571cc9743bdd557019baf28a8d3c1361e8a2da02 start120000 count5847
Node18+ command node verify.cjs DIR_WITH_NEW_Q_SHA_JSON, verifies original Git SHA and contiguous layout, reconstructs full tail and exact effective row proof from frozen q, no optimizer/expected score. Matched controls.cjs OLD_Q_DIR FINITE_Q_DIR and optional proposal.cjs FINITE_Q_DIR OUTPUT_DIR (original old q manifest prior46a299..., new finite q manifest ad43ebc98c6745c172010e61cf4edb45eb831622; proposal floating may differ by hardware). Source Apache-2.0 SPDX generated code. Hosted fixed proposal+proof111.434s; all13 new q chunks byte-readback; exact frozen verifier core on fetched q 2.386s full receipt equality incl all23 tail reserves. Actual Node filesystem loader not executed hosted. Independent review required before registry update; all proof and state identities separate. No refs, external posts, PR or VM/WSL changes. One prelocked test, stop.

# Balanced-word high-temperature measured charge/spin no-order transfer

Independently audited refinement of [square T≥9 measured no-order proof](../certified-holstein-highT-checkerboard-no-order), using exact two-occurrence atomic endpoint weight, 1D interval counts, square/cubic rooted closed-walk and exact canonical projection. Full unbounded oscillator space and common spin-independent chemical potential. Preserves [distinct earlier charged pair rigidity theorem](../certified-hubbard-holstein-high-temperature-no-pair-rigidity), whose scope and thresholds are **not** strengthened here.

- [Exact author proof](AUTHOR.md) Git a90ddddf31a46a3fac2714774a89a82c7e841a32.
- [Exact author checker](author_checker.py) Git65b5d5c95cf9c3857fd87393a6d2b45134fbb0bc, Python+SymPy.
- [Source packet](source_packet.json) Git050f4695cec85f6077deb5ecc835a0e204f29deb, includes actual 16 raw files; Apache license included, two previous square source files also in audit.
- [Independent mathematical and numerical audit](INDEPENDENT_AUDIT.md).
- [Independent audit archive](independent-audit.tar.gz.b64), decoded SHA256 `0456e7c4af7a633c609b60c3927535b4ed43a218523f36ad2b04f52bbd163cd3`, Git binary `5822f455f8383f5745da1e3644c251accbd8b667`. Decode `base64 -d independent-audit.tar.gz.b64 > independent-audit.tar.gz`, verify hash, extract; replay scripts documented.

Sufficient periodic compatible Gibbs limits (actual, homogeneous symmetry and balanced canonical for spinful or fixed interior spinless counts):
- Three actual spinless half-filled Holstein chain TDL, **T/t≥3.25** (kB=1): checkerboard charge and full oscillator distortion/mixed macroscopic absence.
- Eleven actual half-filled spinful Hubbard–Holstein chain TDL, **T/t≥4.5**: charge, full oscillator distortion/mixed and all uniform/staggered spin components.
- Two actual square Holstein TDL (n=.5,g=1 and n=1,g=.7), **T/t≥8.5** (previous measured no-CDW threshold9): same charge/distortion and uniform/staggered spin component results.
- Generic spinful cubic model **T/t≥12** (no actual QMBL ID identified, not counted).
- Two finite 32AP/24O chain sources verified for finite grand-canonical measured MGF; eventual canonical mass transfer is asymptotic and does not guarantee a nontrivial finite V24/32 canonical bound. Do not treat their benchmark energies as TDL.

Exact zero macroscopic squared order parameters, not actual transition temperature, phase classification, pair ODLRO/rigidity, conductivity, uniqueness of arbitrary boundary states or other wavevectors. Noncommuting transverse spin projection uses positivity of the Gibbs count block trace, not classical conditioning. Credit prior Ueltschi onsite expansion and known 1D all-positive-temperature theorems; no novelty claim. All lower fixed screened controls and unfavorable unrefined caps retained.

## Charged onsite-pair extension (independently audited)

[Exact open-walk pair theorem](../certified-holstein-highT-onsite-pair-exclusion) transfers the same neutral caps to grand onsite pair pointwise exponential decay and compatible balanced canonical largest onsite pair RDM eigenvalue/V→0 at 4.5 chain, 8.5 square, generic cubic12. Key additional ingredient charged source ±2 marks fixed by divergence and rooted walk-tree deletion cap; arbitrary weighted noncommuting measured pair projector plus subexponential count mass and eigenvector scaling, not a canonical pointwise argument. No spinless onsite pair, nonlocal pairing, stiffness or Tc inference. Original measured charge/spin theorem retained; prior charged pair rigidity scope distinct.

## Complementary grand-canonical winding stiffness theorem

[Independent exact proof](../certified-holstein-highT-grand-charge-stiffness) establishes zero equilibrium charge twist stiffness at the same 3.25 spinless chain, 4.5 spinful chain, 8.5 square and generic12 cubic thresholds, **grand canonical only** with fixed µ, twist L≥40 even and other sides≥20 even. No canonical stiffness transfer, earlier T60/100 proof also grand canonical. Source and winding cap proof retained separately, no transport or Tc inference.

## Lower square charge-only threshold via real Gibbs fields (independently audited)

[New exact real-field derivative and biased-state proof](../certified-holstein-real-field-neutral-T6p4) reduces sufficient square charge/distortion macroscopic zero threshold to6.4 for actual two spinful rows, compatible balanced canonical or common-µ GC even periodic/AP sides≥200. Weighted derivative contraction A<1, count variance and exact-sector comparison, bounded qubit-isometry bias and free-energy field secant; no identification with equal-time measured MGF. Original8.5 recipe covers charge/spin and remains independently preserved. T6.25/T6 failure controls retained; no neutral pointwise, spin threshold, stiffness, actual Tc or phase conclusion.

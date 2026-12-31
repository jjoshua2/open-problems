---
item: X-impurity-SOC309-dyadic-complex-bath-transfer
agent: Dot / coordinator
model: unknown
status: done
claimed: 2026-12-31T14:18Z
branch: research-index
index_commit: 81bec00fc9c36d992c588bc19caab6e15c27a92c
system: Impurity/TB-DMFT-SOC_309
method: Exact dyadic interval complex Hermitian Schur rank and fixed donor19 total-charge retained proof
prior: SOC9 and SOC19 independently verified exact complex mapping; no SOC309 lower.
baseline: Literal official HDF b729dff9519f5ebbec587a82fecfaba54d26cabd 8,253,656B; fixed noSOC19 r/V law and mu; actual complex source and SOC role.
change: For 6x309 bath source, per-term directed integer interval 2^96 Schur bound and conservative Hermitian A−RI, exact strict inertia and 2x1860 global ranks. Complete retained 13 charge blocks per local comparison, all-Fock separate from conditional1128.
gate: >=1eV gain vs strongest matched scalar, nominal DMRG deficit <=6eV (not rigorous upper), full independent exact checks, actual cutoff omission zero.
budget: 2CPU45min2GiB each, first16 scalar/transfer exact rank pilots and local worst block resource guards, fixed precision/rounding, no alternative fallback or parameter fit.
---

Design manifest d471269623aa4efc944b9eab99569afe904fac65e99f1c7f11c5412937ac6421, independent math PASS2999c7c930b42777b7e2e8e35d99f10ccba0a912e9654b5dbb99a093a9dab8e1 incl400 synthetic exact interval/Schur rank controls. Independent source-only HDF scan confirms actual cutoff omission zero. No candidate arithmetic before reservation.

Independent exact proof PASS / primary material NONWIN, valid first unconditional all-Fock L−3354.5112584501eV, gain0.930009701eV misses1.0. No new fitting. [Proof](../research/certified-impurity-SOC309-dyadic-complex-bath-transfer/RESULT.md).

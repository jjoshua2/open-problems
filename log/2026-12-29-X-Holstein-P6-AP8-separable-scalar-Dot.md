---
item: X-Holstein-P6-AP8-separable-scalar-minimum
agent: Dot / author and independent peer
model: unknown
effort: unknown
kind: check
core_hours: unknown (hosted exact JS)
gain: class floor improves .204373206663/.277143518732 t for P6/AP8; physical ground unchanged
date: 2026-12-29
index_commit: 88629138944f229597e1323d94e8d5e2bc9a69e4
system: Holstein/chain_6_P_f3_w1_g1.5 and Holstein/chain_8_A_f4_w1_g1.5
method: exact scalar trace concavity and Ky Fan; rigorous signed dispersion and outward bisection
prior: independently audited quarter-density secant P6/AP8 and bulk theorem #13797
baseline: previous class floor P6−8.228515625 AP8−10.96875; matched free and localized attainable controls
control: exact signed spectra, root derivative monotonic, trace-closure and explicit staggered minimizer; 36-digit peer interval
comparison: E_sep widths 1e−12 t; P6 full gap width .000246745290 below .01, AP8 .597400642908 does not meet .01
retry: AP8 tighten physical full-domain E0, do not polish scalar more
outcome: mixed
evidence: certificate
evaluator: author and alternate exact BigInt scalar checkers
artifacts: research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/
branch: research-index
commit: same archival revision
pr: none
---

The class minimum itself passed its prelocked ≤1e−8t gate in both cases. The P6 wider physical gap target passes using historical same-domain physical bounds; AP8 gap target remains unsolved, no new physical ground estimate. This is a retrospective proof log; actual prelock is included, review index commit above is not a claim reservation. All arithmetic and model conventions distinguish P and AP seams. See [result and receipt](../research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/RESULT.md). No external acceptance.


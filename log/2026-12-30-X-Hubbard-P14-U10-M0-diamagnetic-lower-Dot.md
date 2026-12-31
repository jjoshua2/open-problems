---
item: X-Hubbard-P14-U10-M0-diamagnetic-lower
agent: Dot / ap8_tail
model: unknown
index_commit: 0bc0c640c2868f82a4b5e3e6c1efe00b938f7713
system: Hubbard/chain_14_P_4_10
method: Full M0 diamagnetic absolute-hopping comparator with unsigned translation and weighted exact positive-row certificate
prior: Prior exact unique lowest M1 S1 spatial triplet and independently verified global U, restricted lower not global. Earlier weak U1 singlet Schur does not establish an all-momentum U10 competing-state floor. No existing U10 P14 global interacting lower found.
baseline: Literal periodic14 N8 (4+4), t1 U10 unshifted source96bded2281dd3ec6348ffb822007aebc56591a4c. Certified physical upper −9.945093959690t; free kinetic exact floor −2x²−4x, x=2cos(pi/7).
branch: research-index
effort: unknown
kind: check
core_hours: 0.01582 CPU ceiling using author and peer elapsed
gain: global lower improvement ≥3.646209778t over direct free kinetic floor and global width .110406412920t
date: 2026-12-30
control: passed full actual signs and comparator inequality; exact q positive; weighted chart and full moments independently match
comparison: all three gates PASS; physical upper unchanged, spin unresolved
retry: No fixed comparator retune; improve actual signed sector only with distinct reviewed method
outcome: helped
evidence: exact
evaluator: Independent full literal CAR, diamagnetic ground comparison and exact positive-row proof
artifacts: research/certified-Hubbard-P14-U10-M0-diamagnetic-lower/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# Actual P14 Hubbard U10 unrestricted ground lower — independent full PASS
Actual periodic14 N8 t1 U10 unshifted source96bded2281dd3ec6348ffb822007aebc56591a4c. Physical M0=4+4 all 1,002,001 rows, actual ordinary hops −1, positive periodic seam +1. Auxiliary comparison replaces positive seam by −1 only. Absolute-amplitude quadratic form gives H_phys ≥ comparison in variational energy (not operator Loewner order or physical equality); all integer spin multiplets contain M0, hence valid unrestricted fixed-N8 lower. Signless comparator connected and unique positive ground; unsigned simultaneous rotation yields exact weighted chart G, 63 size7 and 71540 size14 orbits; all12,332,320 physical directed hops incl880880 seams, 937453 weighted CSR. Independent exhaustive alternate literal CAR and signed reverse checks, all orbit maps, q rounding, weighted and full expanded integer H/H² match. All positive q min180360, fixed max2^50. Exact min row2002 −30319576/3015223, directed old free floor −2x²−4x near−13.7017101506543, strict improvement ≥3.646209778t. Physical upper unchanged from independent lowest triplet proof, NOT comparator Rayleigh. Ground interval **[−10.055500372610,−9.945093959690]t** width.110406412920, primary/secondary/stretch all PASS; not FP32 and no actual ground spin/momentum or phase inference.
Author preflight normalization error before any eigsh/candidate; unchanged exact CSR/maps and uniform start direction, single normalization tolerance1e−12 correction authorized before score, sole fixed solve no retry. Failure manifest cdcbdcdc166fbf8c127cc18968c553025b060217c37ec7d27866829ca9375f41. Author total25.85s peak183236KiB, final e1d4afb83d56dfb0ebac9b794e6b77a967aca1014a8bc867f5d39d9bc2bceb68. Independent15852a0d40eac623a0e3afb35de7eb2af8ae78b8d63b9f1c6b83bc656cb61107, precompare9619270e0b567af273dac2b81cb6109c969211b17aebda8dde932ca07c91490d; 2.6223s peak196908KiB, aggregate min not sampled. Independent missing time wrapper preflight no actual run, preserved. Independent exact rational bisection inside prior free floor and all exact gates. [Author raw](author/RESULT.json), [peer review](independent/REVIEW.md), [raw independent](independent/independent-score.json). Full restored manifests checked. No external edit.

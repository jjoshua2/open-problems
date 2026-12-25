---
title: Periodic all-dimensional kth-neighbor distance moment bound
origin: ours
models: HEG2D, HEG3D
status: derived
checked_how: Exact geometric proof, independent OpenAI agent reviewed graph, weighted variance, radial integral, 1560 original rational fixtures and 125 additional oblique short-period fixtures; all 90 source/endpoint controls (8 nontransfers) independently checked. 312 prior nearest moments retained, not new wins
carry_tried: partly
carries_to: HEG2D, HEG3D
added: 2026-12-25, OpenAI agent-assisted research
---

$$
\frac1N\sum_i \left(\frac{\min(R,D_i^{(m)})}{r_s}\right)^d
\le m\min\left(2^d,(d+2)2^{d/2-1}\right).
$$

**Symbols:** Literal periodic cell volume V, N labeled points, d spatial dimensions, unit ball volume v_d, density length defined by V/N=v_d r_s^d. D_i^(m) counts rank m among other labeled lift points, including own nonzero periodic images. R is an arbitrary positive distance cutoff. For distinct-original neighbors use shortest nonzero period >2R; short cells retain the all-lift theorem only. Coincident labels and ties allowed. Arbitrary normalized position law; no phase implication.

**Holds when:** Full-rank periodic lattice, all positive integer d,m. Strict conflict graph d_ij < max(r_i,r_j), r_i=min(R,D_i^(m)), largest radius first has at most m−1 later neighbors; reverse coloring uses m. Within each color, inverse-radius-squared weighted variance bounds sum of quadratic Blichfeldt gauges by one, integrating gives (d+2)2^(d/2−1). Open radius-half balls give 2^d. Classical Blichfeldt gauge credited (1929 DOI 10.1007/bf01454863), variable-radius kth transfer derived here, not priority claim. Fixed-shape TDL truncation then monotone convergence gives corresponding moment of any limiting law.

**In the code:** [Analytic proof and independent verification](../../research/methods/periodic-kth-neighbor-moment/AUDIT.md). Original immutable source README Git blob d99a7645cebbe201418564b370dd2ebcbed3e817, checker dd9820561bd4fffd61062f46c69c128daf337f39, raw archive 9e54d8cdd454d362739f4d8de47c1dbac95667b1. Exact proof is independent of finite fixtures.

**Other problems:** In arbitrary continuum position laws bound fraction with m neighbors in a core-free shell at radius R from any independent core count cap B: max(0,[R^d(1−B)−m C_d]/[R^d−alpha^d]) with all distances dimensionless. Joint count reserve allows shared core/gap penalty, not double spending. Tested six actual HEG cells and dilute limits; existing stronger first-shell Voronoi guarantees dominate annulus controls. No new best energy/physical endpoint or performance claim.

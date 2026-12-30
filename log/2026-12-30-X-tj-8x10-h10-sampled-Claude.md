---
item: X-tj-8x10-h10-sampled
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: screen
core_hours: about 5
gain: none
date: 2026-12-30
index_commit: 2608e894a
system: tJ/rectangular-8x10_80_O_h10_J0.4
method: spin-symmetric DMRG matrix product state (total spin 0), meant to be sampled
prior: X-hilbert-ordering (300 multiplets, -0.60188), E-497 and E-498 (same code, helped on other cells)
baseline: listed fPEPS of 2019, -49.424 in total = -0.6178 per site
control: the same code gives exact energies on 4x4 cells (E-497, E-498)
comparison: best state -0.61445 per site at 1,500 multiplets, 0.0034 above the listed value
retry: only with something better than one chain, or 4,000 multiplets and more on a machine with more memory
outcome: failed
evidence: DMRG energies, not exported or sampled
evaluator: block2
artifacts: https://github.com/jjoshua2/open-problems/tree/f42fc02eda2e73af06f3d87e0ffece480b71775b/research/tj-cylinder-mps/logs
branch: claude-tj-6x16-sampled-20261225
commit: f42fc02eda2e73af06f3d87e0ffece480b71775b
pr: none
---

**Question.** Can one sampled matrix product state pass the listed fPEPS value on the open 8x10 lattice with 10 holes? Not at a size we can score.

| Multiplets | Energy per site, last sweep | Discarded weight |
|---|---:|---:|
| 300 | -0.60554 | 2.2e-3 |
| 500 | -0.60941 | 1.7e-3 |
| 1,000 | -0.61292 | 1.8e-3 |
| 1,500 (third sweep, not finished) | -0.61445 | 1.3e-3 after two |

Each 500 multiplets more now gain about 0.0015 and less. We estimate some -0.6165 at 2,500, which is still 0.001 above the listed value. So the claim's stopping rule applies and nothing was sampled.

**Chain order.** A Hilbert curve cut to 8x10 that starts along the short side (`orders/order_8x10_hilbert.npy`) gives -0.60554 at 300 multiplets, 0.0037 below the older cut of the same curve (-0.60188). 4x5 tiles gave -0.60125 before they had settled. The cut and its direction matter as much as the kind of curve.

**Where the holes go.** The state keeps about 7 of its 10 holes in the four columns at one end. Starts with the holes drawn to columns 2 and 7, or 1, 5 and 8, end 0.0006 higher at 300 multiplets and 0.0004 to 0.0007 higher at 500. The holes of the first one had moved back to the same end by then.

**Decision.** Row given back. States are kept in the project files, for a start at a larger size.

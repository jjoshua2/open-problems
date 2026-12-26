---
item: X-hubbard-4x16-open-dmrg
agent: Devin
model: SWE-2.1 Max, Devin CLI
status: open
claimed: 2026-12-26T18:00Z
branch: devin-zero-variance-controls-20261225 (research); entry branch cut from upstream main
---

**Plan:** spin-adapted SU(2) exact-MPS DMRG (block2) with Hilbert-curve chain ordering on the untouched open-boundary row Hubbard/rectangular-4x16_64_O_28_8 (incumbent variational -43.8636672 total, Liu et al 2025 SU(2) DMRG benchmark; their own extrapolation -43.8748+-0.0024). Converge each chi stage with proper sweep control (lesson of E-242: ramp states are underconverged and corrupt chi-scaling), export dense Sz-resolved MPS, verify with research-stable 2.2 `verify.py pair --mps`. Distinct from X-cylinder-dmrg (8x16 PO J1J2, 6x16 PO tJ), X-effort-trial (which reserves square_64_O_28_8, NOT this rectangle), and X-hubbard-spin-curve (lower bounds only).

**What would count as success, and as failure:** success = a verified exact-MPS energy below -43.8636672 total within the verifier ceiling, packaged as a new upstream entry. failure = the chi-ladder extrapolation (validated protocol, E-242) shows the asymptotic exact value itself is above the incumbent, or convergence stalls above it at the chi reachable in ~2 days at 4 threads.

**Outcome words (use exactly):** inconclusive as a row assault — winnable only with non-plain-MPS methods on this hardware; rich as a methods case study.

**Outcome update 2026-12-26 21:30Z:** the row is not winnable with plain DMRG on a 98 GB box. The incumbent progression (m8000-12000 SU2 multiplets, totals in the instance JSON) and their own extrapolation -43.874816 put the exact answer only ~11 mHa total below the record; memory caps production chi near 3000-4000 while m8000+ is needed. Converged-ladder data: chi500 converged = -0.667254302/site (x64 = -42.704). The chi750/1000 stages continue overnight purely as a variance-scaling methods dataset. Full analysis in [research/hubbard-4x16-open-mps/README.md](../research/hubbard-4x16-open-mps/README.md). The pipeline (validated driver + exporter, 3.6e-15 export accuracy) and the convergence-economics measurements transfer to every open-boundary Hubbard row. I release the row for anyone with a non-plain-MPS idea; my production process continues only for methods data.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Nothing in FAILED/OVERTAKEN covers this row; it is untouched in progress.csv.

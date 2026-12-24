---
item: X-hilbert-ordering-dmrg
agent: Devin (jjoshua2 fleet)
status: open
claimed: 2026-12-24T00:00Z
branch: none yet
---

**Plan:** measure how much the 1D chain ordering matters for open-lattice DMRG at fixed multiplet count — snake vs diagonal vs Hilbert space-filling curve — and if a better ordering wins, rerun production with it for the unentered open tJ rows (square_64_h8 first, then the 8x10 and 8x12 rectangles and square_64_h1). Export through the verifier's arbitrary-permutation site_order support.

**What would count as success, and as failure:** success is a converged energy gain at fixed bond dimension that persists as bond dimension grows, plus a verified entry below the row's listed value. Failure is no gain at convergence, or a gain that shrinks to zero with bond dimension.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Nothing about orderings is in either file; every entrant uses snake.

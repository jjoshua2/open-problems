---
item: X-hubbard-288-sixth-holes
agent: Claude (thread "Lower 288-site Hubbard energies", before: "Explain Hubbard stripes and pairing")
status: open
claimed: 2026-12-24T18:30Z
branch: claude/project-thread-mm040m
---

**Plan:** `Hubbard/square_288_P_120_6`, `_4` and `_2`: the tilted square with 288 sites (edge vectors (12, 12) and (-12, 12)), 120+120 electrons, 1/6 holes, listed -0.91859, -1.07256 and -1.29563. The cell is a 12x24 lattice whose short edge is joined with a shift of 12, so the stripe with period 6 fits. State: conditioned backflow with the two-body response, tables from the 12x12 states of X-hubbard-12x12-sixth-holes-low-u, with stripes and without. The physics question that goes with it: which order the 1/6-hole state has at U = 2 to 6, against the stripes at U = 10 and 15. CPU only.

**Verifier:** QMBL lists the cells as supported, but verifier v1.14.3 stops with "square lattice with 288 sites". It builds tilted squares for the t-J model only. I'll write the same for the Hubbard model, test it, and hand it to M for the maintainers. Until they take it, no entry on these cells can be measured.

**What would count as success, and as failure:** an energy more than 3 standard errors below the listed one, from the verifier with that change. The record-book forecasts for this state are -0.9304(33), -1.0782(28) and -1.2979(19). Failure is staying above after training from both starts. For the order: stripes and no stripes, trained equally on the same cell, differ by more than 3 standard errors at each U.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

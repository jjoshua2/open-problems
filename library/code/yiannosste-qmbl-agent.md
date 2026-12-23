---
title: yiannosste/qmbl-agent: DMRG and network entries
kind: tensor network
origin: other
author: yiannosste (GitHub account)
link: https://github.com/Yiannosste/qmbl-agent/tree/f25de08d17a9d770e150d8626f558724a208b896
licence: Apache-2.0 (stated in the accepted entries; the repository page could not be opened)
models: tJ, J1J2, Heisenberg, ShastrySutherland
formulas:
tests: verifier scores for each entry, in its log.txt
experiments: O-40
added: 2026-12-23, Claude
---

**What it does:** two pipelines. `dmrg/` runs block2 DMRG with SU(2) symmetry for J1-J2 (`dmrg_b2.py`) and t-J (`dmrg_tj2.py`) and exports to the verifier's format. `nqs/states.py` has symmetric networks with a sign rule. Nine best variational rows: five J1-J2, two t-J, one Heisenberg, one Shastry-Sutherland.

**How to use it:** the t-J script is the one public, accepted, working example of the doped t-J model through the verifier's matrix product format, including the empty doubly occupied index and the change from SU(2) to $S^z$. Its runs took 1.5 to 3 core hours.

**Limits:**
- DMRG suits its open 4x8 and 6x8 cells. Our periodic 8x8 cell is much harder for it.
- 600 multiplets were kept, so these states are improvable with more memory.
- The scripts call block2, which is GPL.

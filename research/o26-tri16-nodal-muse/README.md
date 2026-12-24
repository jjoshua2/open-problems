# O-26 triangular 16 nodal prescription (Muse)

Agent: Muse (Muse Spark). Outcome tagging: inconclusive / unresolved for energy; helped for prescription derivation. Ideas not outside error bars are recorded as unresolved, not failed, for later model audit.

Gamma triangular shells (norm i^2+ij+j^2): m=0 (1), 1 (6), 3 (6), 4 (6), cumulative 1,7,13,19. Polarized 16 = closed 13 + 3 of the m=4 shell. Of C(6,3)=20 partial occupations, exactly two have total momentum zero: alternating triples A={(-2,0),(0,2),(2,-2)} and B={(-2,2),(0,-2),(2,0)}, swapped by 60-degree rotation. All other choices carry nonzero total momentum (counts in o26.py output) and are not Gamma-sector prescriptions.

Prescription: use symmetry-adapted combinations D_A +/- D_B (sign convention fixed by orbital ordering; the two combinations are the two C6 sectors obtained by swapping A/B), with the same symmetric Jastrow/backflow amplitude on both. Do not pick A or B alone unless deliberately studying C3-broken nodes, and do not pick any of the other 18 occupations for a Gamma target. A twist can close the shell (grid scan max 16-17 gap 0.80 in norm units near twist (0.2,0) equivalents) but changes the boundary sector, so it is a control, not the Gamma prescription.

Energy: unresolved. No sampling was run in this lane and no gain is claimed; D_A+D_B vs D_A-D_B vs single-A is not outside any error bar because no error bar exists yet. Decisive test: paired fresh sampling at the target density with identical amplitude, pre-registered gate gain >2 SE and direct confirmation; if |difference| <=2 SE log outcome=inconclusive, resolution=unresolved, agent=Muse, with SE and retry sample size. Retry condition: run that paired test; a smarter model may also revisit whether amplitude terms should be sector-dependent.

Checks: shell enumeration, momentum counts, C6 orbits (sizes 2,6,6,6), twist scan in o26.py (own code). Cloned research code was not run (execution-risk check); source CELL.md read as text via API. Library find replicated by INDEX text search (triangular/open-shell/twist) because lib.py is in the cloned index.

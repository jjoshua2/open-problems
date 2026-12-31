# Which operator does the finished electron-gas state still lack?

Prepared by an AI system (Claude), 2026-12-30, thread "Plan new physics for new records". 2D gas, pair-motion state psi (`qmbl-heg2d-pair-motion`), µHa per electron. Nothing here is a verified energy; all are differences on our own samples of psi².

The spin projection (1 - S²/6) psi works because it acts on the *whole* state, not on its determinants. So I tried other operators on the whole state.

| Operator on psi | Program | 26 e, rs 10 | 26 e, rs 1 | 42 e, rs 10 |
|---|---|---:|---:|---:|
| exchange of an up and a down electron, one weight (the known projection) | `ex.py`, `exa.py` | 20.0 | 113.0 | 9.0 |
| the same with a weight g(r_ij), extra gain in sample (an upper limit) | same | 2.2 | 1.7 | 0.5 |
| one electron displaced, sum_i f(p_i) | `sh.py`, `sha.py` | 0.1 | | |
| all up electrons slide against all down ones | `sl.py`, `sla.py` | 0.00 | 0.4 ± 0.5 | |

The state has the full symmetry of the square cell to 13 digits (turns, mirrors, inversion, shift, all spins flipped). Total spin was the only broken symmetry.

**Asking the local energy (`lib2.py`, `liba.py`).** For 123 operators O (pairs, backflow, three positions, pairs of pairs, and all products of two momenta with a smooth function of the distance) I measured the force <(O psi/psi) E_L>. It needs no H on O psi, so 20,480 samples take 3 minutes.

| | 26 e, rs 10 (20,480) | 42 e, rs 10 (18,432) | 26 e, rs 1 (16,384) |
|---|---:|---:|---:|
| spread of the local energy | 345 | 229 | 7,948 |
| share explained on held-out samples, all 123 | 9.9% | 3.3% | none |
| two momenta coupled by a tensor, p_i H(r_ij) p_j | 2.0% | 0.9% | 0.1% |
| pairs, backflow, three positions, pairs of pairs | 0.0% each | none | none |

- At rs 10 everything of zeroth and first order in the momentum is used up. What is left at long distance is of second order in the momentum.
- **Its price (`cost2.py`):** the best mixture costs 4,000 to 5,000 per unit weight, so the gain is force² / cost = 0.099 x 345² / 4,000, about **3 at 26 electrons** and 0.4 at 42 if the price is the same there (not measured). That is no more than the error bar of an entry.
- The other 90% of the spread is not explained by any of these functions. Half of it sits in the eighth of the samples nearest to a zero of psi.

**Traps.** Products of two momenta on psi are singular where two electrons meet; `lib2.py` takes the contact part exp(-a l exp(-r/l)) out first. Next to a zero of psi the differences fail: one sample of 648 changed its value tenfold with the step (0.04, 0.02, 0.01 rs) while the next two and five others were steady, so `trim.py` leaves the largest one or two out. <psi|H O psi> must be taken as <(O psi/psi) E_L psi²>; the other order gave a false gain of 14 for displaced electrons.

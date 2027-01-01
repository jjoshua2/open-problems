# Finite catalogue lower-bound gap audit (January 1, 2027)

This is a **retrospective prioritization audit, not a new certificate, official leaderboard result, or true-energy error measurement**. It compares the exact active lower ledger, strongest parseable registered explicit variational upper, and separate listed numerical comparator snapshot on the pinned 1,868-instance catalogue. Every lower bound is an inequality E0≥L, not an estimate of equality. For L≤E0≤U with both endpoints of the same nonzero sign, the worst relative lower-bound deficit over the interval is (U−L)/|U|; intervals touching/crossing zero are labeled no finite relative guarantee rather than assigning a misleading percent. The nominal comparison (E_listed−L)/|E_listed| is merely a screening gap against a numerical/variational central value, not rigorous E0 error. Actual uncertainty and near-zero energies matter.

| Scope | Count |
|---|---:|
| Active finite lower certificates | 1,868 |
| Open targets | 1,474 |
| Explicit paired lower/upper | 646 |
| Certified relative lower deficit ≤10% | 205 |
| Certified relative lower deficit ≤1% | 97 |
| Certified relative lower deficit ≤0.1% | 78 |
| Paired but no 10% guarantee | 441 (including 100 zero-crossing/touching) |
| Open snapshot rows with numerical listed comparator | 941 |
| Nominal 0–10% gap | 464 |
| Nominal >10% gap | 476 |
| Nominal >50% gap | 170 |
| Listed rounded/statistical value slightly below rigorous lower | 1 |

The latter is Holstein chain4 P e4 w4 g2, a very small listed-display rounding deviation, not a demonstrated certificate failure. The 927 entries lacking a listed value in this snapshot are not counted as nominal close or distant. 1,222 have no registered explicit upper; no guarantee is inferred from nominal VMC results. `gap-audit.csv` retains exact values, source row references and method, flags and both comparison categories per instance. Holstein historical registry physical values are full totals, while listed values for these cells are per lattice site; explicitly divide the raw total by site count. Spin physical values are S·S per site (four-Pauli scale handled separately); QDot2D uses effective-Ha total. All 646 raw total comparisons have L≤U; historical upper rows are reduced to their strongest exact leading rational/decimal value in the shared registry.

**Priorities** (count >10% nominal / entries with comparison): Hchain 167/192, hydrogen solid 11/11 and Hsheet 3/3 are conspicuously loose; electron gases HEG3D 182/244, HEG2D 37/73; Hubbard54/118; relatively tighter magnets J1J2 1/97 and Heisenberg3/45. Near-zero gas energies can make percentage gaps extremely large, so use absolute Hartree/electron gap as well before selecting a target. Prefer rigorous named-basis Hchain transfers, solid/sheet lower methods, and first useful explicit upper bounds; do not spend routine effort polishing previously resolved small models at the expense of material gaps.

Pinned branch proof state `89d50737aced5518a7eddae4b00ba82278a12bc2` includes full Spin118 lower coverage. Input Git blobs exact: lower `2714dba2f0862939cb65dfa9b79698cc30127ca6`, upper `d907cdefd09b23dedc2cb5edcf596e327dd055c9`, progress `fac5fd5f2f6fbaf105560c7a5308a90254aefaca`. Reproduce by running `python gap_audit.py <checkout-of-pinned-index> --output gap-audit.csv`; script asserts all three input Git blob digests, exact fraction checks, count breakdown and normalization. Output SHA-256 `eebc532da7e089e4d0b1a49fd67de53beef56f9926b9e444ac3eac065091ccae`; script SHA `bf8e98d6911a123b8cd1ccc161a08a0f4755f280f2f651e12fd551f2e4f35aea`. A future refreshed audit should use a new snapshot rather than mutate pinned inputs silently.

# Exact grand-canonical even charge staircase in finite spinful Holstein P4

Actual four-site periodic spinful Holstein, t=1, ω=4, g=2, U=0, full infinite oscillator, all particle-number and spin sectors. Exact closed convex hull of canonical ground energies gives **N=0→2→4→6→8 as chemical potential increases**; all four odd-number sectors are strictly excluded for every real μ, including at exact transitions. The finite lowest energy changes by successive *pairs*, not a claim of dynamics or a superconducting phase.

At each actual transition, exactly the indicated adjacent even particle numbers coexist. All grand ground states are total-spin singlets, including coexistence mixtures or superpositions, because every winning canonical sector is spin S=0. A number measurement has even outcomes, though its expectation can be odd. The following are directed enclosures of the crossing locations, not exact equality:

| Crossing | μ/t lower | μ/t upper |
|---|---:|---:|
| 0→2 | −3.0608432028555 | −3.0606420248325 |
| 2→4 | −2.0853523069665 | −2.0851511289430 |
| 4→6 | −1.9148488710570 | −1.9146476930335 |
| 6→8 | −.9393579751675 | −.9391567971445 |

Width of every crossing enclosure ≤.0002011780235t. Interior even plateau widths: N2/N6 at least .975289717866t, N4 at least .170302257886t. Uniform all-real-μ odd-sector excess ≥.0606420248325t (N1/7), ≥.547854775099t (N3/5). All fixed retrospective gates passed independently. Prior positive pair-binding result alone was not this complete charge diagram.

Exact unshifted both-spin particle-hole relation E(8−N)=E(N)+4N−16, all spin sectors, N0=0/N8=−16 and N1≥−3/N7≥−15. Conservative lower odd versus adjacent even upper chord excludes odd globally, and strict directed consecutive even slope differences prove the entire even lower convex hull; PH gives reflection about μ/t=−2. Source-bound prior certified full-oscillator energies only, no new solver or target wavefunction. No finite-temperature phase or TDL, no new canonical energy record. [Independent exact proof](evidence/FINAL-REVIEW.md), [complete Fraction output](evidence/PEER-RESULT.json), [author proof and BigInt checker](evidence/AUTHOR-NOTE.md).

Reproduce in evidence directory: `sha256sum -c FINAL.sha256`; `sha256sum -c PRECOMPARE.sha256`; `python3 -B independent.py`; `python3 -B compare.py`. All exact fields and author BigInt output agree. Initial preview with incorrect outward rounding of *guaranteed windows* is preserved; exact fractions were already correct and final display corrected to inward rounding before freeze. Manifest SHA1846b5fdb448c51462966dfa628ac25ffafa7709bedd5ed9b0034a2e79ce22ed.

# Exact finite four-particle charge jumps and complete half-filled plateau — independent FULL PASS

Actual unshifted periodic 4×4 spinless t–V Hamiltonian, t=1 and V/t=10, literal official source blob d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c (catalogue N5; N3, N4 and N8 are auxiliary sectors of the same Hamiltonian). Total energy and chemical potential in t units. No separate official auxiliary entry or new variational score.

**Direct finite ground-state number jumps N=4→8 and N=8→12.** Each crossing is enclosed to width 2.5025×10⁻¹³ t. With μ*=(E₈−E₄)/4, the exact full open half-filled plateau is μ*<μ<40−μ*.

| Endpoint | rigorous μ/t enclosure |
|---|---|
| N4/N8 | [1.24162010464797725, 1.2416201046482275] |
| N8/N12 | [38.7583798953517725, 38.75837989535202275] |

Only the adjacent two indicated number sectors coexist at each endpoint (within-sector degeneracies or coherent/mixed ground states allowed). All μ strictly inside have fixed N8. The guaranteed width is at least 37.516759790703545t, versus prior sufficient 27.2t. An open N4 interval immediately below the first crossing, and its PH N12 reflection, each have width at least .01162010464797725t.

## New exact certificate and independent comparison

Fixed prospective cut E_N=3>−181/25 t = −7.24t. All 560 physical 3-particle masks, 35 free signed translation orbits, 16 complete 35×35 Gaussian-integer Hermitian momentum blocks. Authors used an exact fraction-free Bareiss check of 25B+181I; independent peer used literal full signed Fourier vectors and exact rational-complex LDL*, reconstructing every matrix. All 560 strict leading principal minima/pivots passed; all 19,600 B entries, all 19,600 shifted A entries, all 560 determinant prefixes, and every signed CAR transition, translation/orbit mapping and counts agree. The literal graph has 32 bonds, 5824 directed legal CAR hops, 448 occupied bond events, 8960 translation checks, 143360 signed group products and 93184 hop covariance checks. Exact controls passed before the target was enumerated. No eigensolver, numerical fit, alternate threshold, or retries. Author target 2.532s, full 81.36s, peak RSS 27568 KiB; peer complete 122.114s, peak RSS 18083840 bytes.

The authenticated inherited N4 and N8 total-energy intervals are [−6.024374478504,−6.024374478503] and [−1.057894059911091,−1.057894059911090]t. N5,6,7 and PH partners N9,10,11 have previously certified positive all-μ chord excesses. Repulsive free-fermion floors at N0,1,2 (0,−4,−6) and the new N3 floor dominate those sectors versus N4 across [1.23,1.25]t. At the crossing, N3 excess is at least .02599458315097725t. Exact signed bipartite particle-hole E_(16−N)=E_N+40(8−N) reflects the crossing about μ=20t. For all N<8, Ω_N−Ω₈ strictly increases with μ, and for all N>8 the reflected inequality applies; thus the complete half-filled interval follows, not merely a sufficient subinterval. All inherited fractions independently reproduced.

This is a finite-system charge-response certificate, not proof of thermodynamic phase separation, macroscopic compressibility, binding mechanism, or a complete charge diagram outside the plateau. See [prospective design](DESIGN.md), [author result](author/RESULT.json), [independent review](peer/REVIEW.md), [cross-comparison](peer/CROSS.log), [exact endpoints](peer/CONSEQUENCES.json), [complete evidence and restore](archives/RESTORE.md).

Reservation 38daec8e52b0a98611e9be20ac8cc579442a53fa / clean postclaim audit cc1633c60323f128e0a275882a978915636d5adc7ac86ee35dd7d7b1098484a9. Author FINAL dc687f6df83f667332407769f445558348891074cc9ebb7c2bbb7db14ba0058d; independent PRECOMPARE b10761d12f95cf8cc5b8f216ed67217a99e1c0edfb5def44f96916e8b1a5b53d; independent FINAL b6b6dc0bec985dab9776824f085bbacac6f0b6366fa9630a87086eb82e0b26ae. Both froze their raw results before comparison.

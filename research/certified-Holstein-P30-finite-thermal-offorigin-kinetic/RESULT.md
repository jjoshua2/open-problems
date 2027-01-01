# Certified positive off-origin thermal lattice distortion in the finite P30 Holstein chain

For the literal periodic 30-site, spinless one-electron Holstein Hamiltonian, t=1, omega=1/2 and g=1.51986841536, and all 0≤kBT/t≤0.003, the full oscillator Gibbs electron-relative static mean deformation outside the electron site is rigorously bounded below by **199/100000000 = 0.00000199** of the normalized total deformation. The zero-temperature independently certified lower is 6414835419079574170241075837/428138111375560256328629747712, which also exceeds 1/1000000. All positive-temperature kinetic and integral gates passed in two independent actual directed arithmetic implementations.

The independent proof uses the exact periodic imaginary-time phonon equation of motion (not a finite oscillator truncation). If K denotes the electron hopping operator, the electron autocorrelation deficit satisfies C_out(s)≥A s−3s² for A=−〈K〉. The matched fixed-reference Gibbs entropy/free-energy bound guarantees A≥0.1 throughout the prescribed interval (the stronger certified numerator margin is at least 0.185764076673587). Integrating the exact positive harmonic kernel over the disjoint symmetric short-time intervals of length 0.01/t proves the stated rational bound. Positivity and trace-domain justifications, exact commutator, relative uniform-mode cancellation, periodic integral normalization, and literal model pins are in the prospectively reviewed design and independent generic controls.

## Physical implication when combined with the earlier separate certificate

The earlier independently evaluated fixed thermal static secants established the following outward bounds (moderate g=0.812403840464; same temperature interval):

| Coupling | Electron-centered normalized mean deformation | Off-origin normalized mean deformation |
|---|---:|---:|
| moderate | [0.292075233487, 0.558248515487] | [0.441751484513, 0.707924766513] |
| strong | [0.831615927060, 0.99999801] | [0.00000199, 0.168384072940] |

The guaranteed increase in center share is at least 0.273367411573 (27.3367 percentage points). Both coupling cells have strictly positive centered and off-origin mean deformation throughout the interval. The positive strong lower is from the **new separate proof**. The original combined trial failed its quantitative strong off-origin requirement and remains a documented NONWIN; no old gate or result was changed.

This is a finite-system normalized conditional mean displacement, not electron-density localization, a phonon occupation probability, entanglement, a phase transition, a transport coefficient, or a claim about temperature-monotonicity. No new energy endpoint, eigensolve or oscillator-number cutoff.

## Independent replay and custody

A exact rational Taylor/log scheme: 43 unrelated generic controls pass, target native exit0, full PRECOMPARE 6c4b326f4559c7e6115301ea8fb7fff8475d956d31b0278567b2ebf0e4739f0a. B directed Decimal scheme: 31 unrelated generic controls pass, target native exit0, PRECOMPARE aabc9f680895651443399a5a10cf425500114318ef3d3432c67b65ca75e0e5cc. Both original shared 180s budgets, elapsed 60.41/60.26s; 128MiB AS/RSS/16MiB scratch per lane and separate CPU affinity; both pass. Independent frozen comparison checks exact interval overlaps, provenance, controls, resource guards and both target manifests: [review](CROSSCOMPARE.md), [raw comparison](COMPARE.json), [manifest](FINAL.sha256). Full reproducible evidence in the three transport parts; [restore](RESTORE.txt). See [prospective design](../Holstein-P30-finite-thermal-offorigin-kinetic-design/DESIGN.md) and original [combined NONWIN](../Holstein-P30-finite-thermal-static-deformation-signed-metadata-nonwin/RESULT.md).

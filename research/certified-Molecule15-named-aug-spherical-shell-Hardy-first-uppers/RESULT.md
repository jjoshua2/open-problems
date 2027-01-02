# 15 certified first molecule upper envelopes: fixed one-center named augmented basis

Both independent finite-basis proof implementations and both actual independent readbacks pass. This is a **coverage-only** result: all fifteen upper bounds are positive and deliberately loose. They do not establish binding, exact ground energies, a phase, or a numerical leaderboard record.

## Method

For the literal neutral singlet QMBL molecule in the named aug-cc-pCVQZ/5Z basis, choose the first highest-Z nucleus, the last literal genuine standalone spherical S/P/D/F shell of that element, and occupy the first N/2 of their sixteen orthogonal normalized spatial functions with both spins. Membership is verified in the exact pinned augmented and parent Gaussian basis. The normalized determinant is admissible for the actual projected finite-basis Hamiltonian.

The diagonal shell kinetic and on-center Coulomb terms are evaluated with rigorous directed arithmetic. Dropping negative remote nuclear attractions and nonnegative same-spin exchange terms only increases the energy. Hardy/Cauchy bounds every direct electron pair by the lesser of the two rigorous kinetic-based radicals. All nuclei, including H, and every positive nuclear-repulsion term remain. The result is an upper envelope for the expectation, not an exact evaluation of it. It therefore is also a ground-energy upper bound by the variational principle.

Two independent producer lanes used direct per-pair and grouped shell-multiplicity arithmetic, with directed 256 and 320-bit enclosures, respectively. Separate exact readback code reconstructed all 1769 electron and 139 nuclear pairs per full target cohort, plus both maximum-shape unrelated synthetic controls (38 groups, 140 cases). Both original 120-second guards passed and no resource cap was adjusted. Actual native CPU was 0.847345 s (A) and 0.670989 s (B), excluding development and independent review. The independent comparison found overlap for all fifteen envelope intervals, maximum common hull below 1.25e-74 Ha, and identical conservative outward-rounding total endpoints. That numerical accuracy describes only the loose envelope, not the true ground energy.

| Actual instance | Total upper (Ha) | Physical upper (Ha/electron) |
| --- | ---: | ---: |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcv5z | 120511855999/1000000000 | 120511855999/16000000000 |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcvqz | 62999207499/500000000 | 62999207499/8000000000 |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | 653374859057/1000000000 | 653374859057/30000000000 |
| Molecule/CH4-g622e3f_q0_s0_augccpcv5z | 6927911403/200000000 | 6927911403/2000000000 |
| Molecule/CH4-g622e3f_q0_s0_augccpcvqz | 36101962393/1000000000 | 36101962393/10000000000 |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | 188664052331/1000000000 | 188664052331/18000000000 |
| Molecule/CO-R2.173_q0_s0_augccpcv5z | 2316520357/25000000 | 2316520357/350000000 |
| Molecule/H3N-g4865db_q0_s0_augccpcv5z | 4269931473/125000000 | 4269931473/1250000000 |
| Molecule/H3N-g4865db_q0_s0_augccpcvqz | 35801837799/1000000000 | 35801837799/10000000000 |
| Molecule/HLi-R3.015_q0_s0_augccpcv5z | 299346707/200000000 | 299346707/800000000 |
| Molecule/HLi-R3.015_q0_s0_augccpcvqz | 1505904039/1000000000 | 1505904039/4000000000 |
| Molecule/Li2-R5.051_q0_s0_augccpcv5z | 234320477/50000000 | 234320477/300000000 |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | 89892262429/1000000000 | 89892262429/14000000000 |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | 102487405479/250000000 | 34162468493/2000000000 |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | 44260696067/100000000 | 44260696067/2400000000 |


## Evidence and scope

- [Complete exact independent crosscomparison](COMPARE.json)
- [Independent final B and A/B cross-review](INDEPENDENT-REVIEW.md)
- [A actual readback](LaneA-independent-actual-audit-v4.py) and [A log](LaneA-independent-actual-audit-v4.log)
- [B actual and cross-readback](LaneB-independent-actual-cross-audit.py) and [B log](LaneB-independent-actual-cross-audit.log)
- [B antecedent static core review](LaneB-antecedent-core-review.md); corrected exact unordered omission census is retained in the activation/review evidence.
- [Reproducible evidence archive](REPRODUCIBLE-EVIDENCE.tar.gz), SHA-256 `efc43f32d898901e896978018905b98d99e79448b07fefaacc61c129ca642f53`, including immutable source twins, original one-shot authority and clocks, all 30 literal target receipts, four synthetic receipts, both native observer traces, producer source, source and activation reviews and stage seals.
- [SHA-256 checksums](SHA256SUMS)

The upper registry adds exactly the 15 previously missing named augmented-basis cases; the lower ledger is unchanged. Coverage advances from 1,463 to 1,478 paired rows out of 1,868. Remaining eighteen uncovered molecular rows are outside this scope (Roos and ECP).

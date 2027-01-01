# Charge-preserving kinetic bound, progress notes

Item: X-hubbard-preserving-defect-bound. Claim commit 6fc498ae2 on research-index.
Pre-claim index_commit f9c62da12acb64c50d8305c33694ba9ba75d92b9.

Question: for the half-filled Hubbard chain, is the ground-state charge-preserving kinetic energy bounded by twice the double occupancy, sharpening the published operator constant 4?

## Established so far

- Operator bound remains |K_pres| <= 4 <D>. The local inequality h_pres,bond + (delta_i+delta_j) >= 0 holds, and the coefficient 1/2 fails as an operator inequality.
- Ground-state diagnostic ratios |<K_pres>|/<D>: P6 max 1.73874 near U=2.5; P10 max 1.73358 near U=2; P12 max 1.48610 near U=2; O12 bond max |k|/delta 0.4351. All below 2. Excited states of P6 exceed 2, so no operator inequality can give the constant 2.
- The preserving-channel probability can exceed half the bond defect expectation (P6 max channel/delta 0.5132, O8 0.6169), so |k| <= channel <= delta/2 does not prove the bond form.
- There is a diagonal sign gauge S, constant on each site: even sites contribute -1 unless doubly occupied; odd sites contribute -1 if empty. Local enumeration shows every preserving hop changes this sign and every changing hop preserves it. Hence S K_pres S = -K_pres and S K_change S = K_change, so every ground state has <K_pres> <= 0.
- <H0 - E> = |<K_pres>| for H0 = K_change + U D, and H0 - E >= 0 as an operator because H0 = (H + S H S)/2.
- A linear shift 2D + K_pres + lambda (H-E) becomes positive semidefinite for moderate lambda on L<=10, but for finite chains this is equivalent to the desired ground-state inequality, so it is not an independent proof.
- Let deg_pres count directed preserving hops. Then |<K_pres>| <= <deg_pres> for real states, and <deg_pres> = sum of bond channel probabilities. On P6, max <deg_pres>/(2<D>) = 1.02638 at U=5, so <deg_pres> <= 2<D> is false. At that point |<K_pres>|/<D> = 1.478.

## Status

No proof yet and no counterexample. Numerical evidence is diagnostic exact diagonalization, not a certificate.

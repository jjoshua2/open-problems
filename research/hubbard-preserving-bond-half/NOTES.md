# Bond route to the preserving-kinetic constant 2

Item: X-hubbard-preserving-bond-half.
Claim commit: 7b8c0e75961a0db5f64e96fb7aa63b19d044ff4b.
Pre-claim index_commit: cd722594bf068c9941193486b07f751bfd0b75a1.

Checkpoint, not a finished result.

## Identity

On a bond, let delta be the expected number of defects on its two sites. The local operator delta/2 - Hp, where Hp is the negative of the local preserving kinetic operator in the occupation basis used here, has eigenvalues -1/2, 0, 1 and 3/2.

- A: weight of the four antisymmetric channel modes, eigenvalue -1/2.
- S: weight of the four symmetric channel modes, eigenvalue 3/2.
- T: weight of the four two-defect configurations, eigenvalue 1.
- Z: weight of the both-singly-occupied configurations, eigenvalue 0.

The absolute bond preserving kinetic expectation equals A - S. Also delta = A + S + 2T.
Therefore |k_b| <= delta_b/2 if and only if A <= 2T + 3S.

The diagonal sign gauge swaps A and S and leaves T fixed.

If every bond satisfies the inequality, then |<K_pres>| <= 2 <D>, because the bond defects sum to 4 <D> on a periodic chain and to at most 4 <D> on an open chain.

## Diagnostic scan

Sparse binary64 ground states. Maximum bond ratio |k_b|/delta_b:

| chain | max ratio | location |
|---|---:|---|
| O4 | 0.409378 | U=1.5, bond (1,2) |
| P4 | 0 | preserving kinetic vanishes |
| O6 | 0.421185 | U=1.5 |
| P6 | 0.434684 | U=2.5 |
| O8 | 0.431284 | U=1.5 |
| P8 | 0.313132 | U=2 |
| O10 | 0.433408 | U=1.5 |
| P10 | 0.433396 | U=2 |
| P12 | 0.371524 | U=2 |

All scanned ground-state bonds stayed below 1/2. An excited state of P6 at U=1 has bond ratio 0.575694, so the bond inequality is not an operator inequality.

The stronger comparison A <= 2T fails on open-chain end bonds, for example O4 at U=2.5 gives 2T - A = -0.06404. The symmetric weight is needed there.

## Free fermions

At U=0, half filling, each site has defect probability 1/2, so delta_b = 1. The bond preserving kinetic expectation has absolute value |2 G (1 - 4 G^2)| when |G| <= 1/2, where G is the neighbor one-body correlation. Since |G| <= 1/2, the maximum is 2/(3 sqrt(3)) = 0.384900179 at |G| = 1/sqrt(12). This proves the bond inequality at U=0 on nondegenerate half-filled chains.

## Gap

No proof and no counterexample yet for U>0.

# Bond route to the preserving-kinetic constant 2

Item: X-hubbard-preserving-bond-half.
Claim commit: 7b8c0e75961a0db5f64e96fb7aa63b19d044ff4b.
Pre-claim index_commit: cd722594bf068c9941193486b07f751bfd0b75a1.

## Setup

Half-filled Hubbard chain, even L >= 4, open or periodic, t = 1, H = K + U D.
K_pres is the part of K whose hops leave the double-occupancy count unchanged.
On a bond, delta is the expected number of defects on its two sites, and k_b is the bond contribution to the preserving kinetic expectation.
The local matrix Hp in the code is the negative of the physical preserving hop in the two-site occupation basis, except that the periodic seam can reverse the orientation sign. Absolute values are used for the bond ratio.

## Proved identities

The local operator delta/2 - Hp has eigenvalues -1/2, 0, 1 and 3/2.

- A: weight of the four antisymmetric channel modes.
- S: weight of the four symmetric channel modes.
- T: probability that both sites are defects.
- Z: probability that both sites are singly occupied.

Then |k_b| = A - S and delta_b = A + S + 2T, checked to 2e-16 on O4, O6, P6, O8, P8, O10 and P10.
The bond inequality |k_b| <= delta_b/2 is equivalent to A <= 2T + 3S.
The diagonal sign gauge of the previous item swaps A and S and leaves T fixed.

The absolute bond contributions sum to at least |<K_pres>|. The bond defects sum to 4 <D> on a periodic chain and to at most 4 <D> on an open chain.
Therefore, if every bond satisfies |k_b| <= delta_b/2, then |<K_pres>| <= 2 <D>.

On a periodic chain the bonds are equivalent, and the absolute bond ratio equals |<K_pres>| / (4 <D>). The bond inequality is then equivalent to the global constant 2.
On an open chain the bond inequality is sufficient for constant 2, but stronger.

A global form of the same comparison is <N_dd> + sum_b S_b >= <D>, which is equivalent to constant 2 on periodic chains and sufficient on open chains. Here N_dd is the expected number of bonds with two defects.

## Free fermions

At U = 0, on a nondegenerate half-filled chain, each site has defect probability 1/2, so delta_b = 1.
The bond preserving kinetic expectation has absolute value |2 G (1 - 4 G^2)| when |G| <= 1/2, where G is the neighboring one-body correlation.
Since |G_ij|^2 <= G_ii G_jj = 1/4, the maximum of 2 g (1 - 4 g^2) on [0, 1/2] is 2/(3 sqrt(3)) = 0.384900179, at g = 1/sqrt(12).
Thus |k_b| <= 2/(3 sqrt(3)) < 1/2 = delta_b/2.
The formula matches exact diagonalization on O6, P6, O8 and P10 to 1e-12.

## Diagnostic exact diagonalization

Sparse binary64 ground states, not certificates.

| chain | max |k_b|/delta_b | where |
|---|---:|---|
| O4 | 0.409934 | fine scan, U about 1.62 |
| P4 | 0 | preserving kinetic vanishes |
| O6 | 0.421185 | U=1.5 |
| P6 | 0.434762 | fine scan, U about 2.38 |
| O8 | 0.431999 | fine scan, U about 1.62 |
| P8 | 0.313132 | U=2 |
| O10 | 0.434154 | fine scan, U about 1.62 |
| P10 | 0.433396 | U=2 |
| O12 | 0.435078 | U=1.5 |
| P12 | 0.371524 | U=2 |

P14 was started and killed by the 3 GiB cap before any ratio was printed.
All completed ground-state bonds stayed below 1/2.
An excited state of P6 at U=1 has bond ratio 0.575694, so the bond inequality is not an operator inequality.
The stronger comparison A <= 2T fails on some open-chain bonds, for example O4 at U=2.5 gives 2T - A = -0.06404.

The concavity bound |<K_pres>| <= E(1) - E(2), from the even ground-state energy of K_change + lambda K_pres + U D, is too weak on P6 at U=2.5: E(1)-E(2) = 2.4362 while 2 <D> = 1.952.

## Gap

No proof and no counterexample for U > 0. The U = 0 case is proved. The interacting bond inequality remains open, and so does the global constant 2.

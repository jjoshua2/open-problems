# Adjacent-defect bound for half-filled Hubbard chains

Item: X-hubbard-ndd-half.
Claim commit: bce944434f4993748d513865ac9352eaa29e38c1.
Pre-claim index_commit: b2c7fdd899d86c2b834bc0ad412ff2ddef7cf5a0.

**Outcome: inconclusive.** No proof and no ground-state counterexample.

## Setup

Half-filled Hubbard chain, t = 1, H = K + U D. A defect is an empty or doubly occupied site. N_dd counts bonds whose two endpoints are both defects. D counts doubly occupied sites. The target is the ground-state inequality <N_dd> >= <D>/2. If it holds, the earlier counting bound gives |<K_pres>| <= 3 <D>.

The original preserving-bound notes state the hypothesis for even L >= 4, open or periodic. This check also includes odd lengths.

## Proved identity

Let inc be the number of incidences between doubly occupied sites and neighboring defects. Let I_d count doubles whose neighbors are all singly occupied, and let A2 count doubles with two defect neighbors. Configuration by configuration,

inc = D - I_d + A2.

On a bipartite chain, the particle-hole transformation of both spins preserves the Hamiltonian on the half-filled space, preserves defects, and exchanges doubles with empty sites. It therefore exchanges the double-to-defect incidence with the holon-to-defect incidence. Each defect-defect bond contributes two such incidences, so <inc> = <N_dd> whenever the ground-state expectation is particle-hole symmetric. Then

<N_dd> = <D> - <I_d> + <A2>.

Since A2 >= 0, the bound <I_d> <= <D>/2 is sufficient for <N_dd> >= <D>/2.

This particle-hole step uses bipartiteness. It applies to open chains and to even periodic rings. It need not apply to odd periodic rings: on P5 at U=4, <inc> - <N_dd> = -1.34e-4, and on P11 at U=4 the difference is 8e-6. On O5, O6, O7, O9 and P6 the two expectations agree to about 1e-14.

## Free fermions

For a half-filled free chain, the two spins are independent. With g = <c_i^dagger c_{i+1}> for one spin,

<defect_i defect_{i+1}> = 1/4 + 4 g^4,

and <D>/L = 1/4 when each spin density is 1/2. On the infinite periodic chain g = 1/pi, so

<N_dd>/<D> = 1 + 16/pi^4 = 1.164255...

Finite free chains stay above 1.08 in the scan. This does not control U > 0.

## Diagnostic exact diagonalization

Sparse binary64 ground states, not certificates. One core, 3 GiB cap.

Even Sz = 0 sectors, U from 0 to 40:

| chain | minimum <N_dd>/<D> | at U |
|---|---:|---:|
| O4 | 0.982299 | 4 |
| P4 | 1.001239 | 40 |
| O6 | 0.981852 | 4 |
| P6 | 0.976408 | 4 |
| O8 | 0.981903 | 4 |
| P8 | 0.994948 | 8 |
| O10 | 0.981985 | 4 |
| P10 | 0.975481 | 4 |
| O12 | 0.982066 | 4 |
| P12 | 0.988942 | 6 |

Odd chains, lowest half-filled spin sector:

| chain | minimum <N_dd>/<D> | at U |
|---|---:|---:|
| O3 | 0.800000 | 0 |
| P3 | 1.000000 | 0 |
| O5 | 0.949824 | 2 |
| P5 | 0.973167 | 4 |
| O7 | 0.968667 | 3 |
| P7 | 0.975350 | 4 |
| O9 | 0.975048 | 3 |
| P9 | 0.977596 | 4 |
| O11 | 0.977718 | 4 |
| P11 | 0.979103 | 4 |

Negative U from -8 to -0.5 on O4, P4, O6, P6, O8 and P8 increases the ratio above the U=0 value.

Degenerate U=0 ground spaces were mixed at random. The smallest mixture ratio found on P4 was about 0.78, still above 1/2. Odd periodic ground sectors are twofold degenerate, and the mixtures kept the same ratio.

Polarized sectors can fall below 1/2, but they are not ground states. Examples at U=0: P7 with 6 up and 1 down has ratio 1/3 and energy -3.801938, while the lowest sector has energy -8.542877. P9 with 8 up and 1 down has ratio 1/4 and energy -3.879385, while the lowest sector has energy -11.170245. P11 with 9 up and 2 down has ratio 0.454251 and energy -7.520479, while the lowest sector has energy -13.768719.

The isolated-double fraction <I_d>/<D> stayed below 0.21 on the chains checked, including about 0.16 at U=0.

## Gap

The identity reduces the bipartite problem to a bound on isolated doubles, but that bound is not proved. Global sector-norm estimates are too weak at fixed U, because the band norms grow like sqrt(L). No ground-state counterexample was found, including odd lengths, negative U, and degenerate mixtures.

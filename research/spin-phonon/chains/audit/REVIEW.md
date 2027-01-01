# Independent check of Heisenberg chain certificates

**PASS.** Every row of the six finite Hamiltonians through 24 sites satisfies the proposed integer inequalities. The P8 ground enclosure contains the tighter independent characteristic-polynomial and leading-minor interval. All six P8 rounding words agree. Both endpoints improve strictly for each of the five remaining small graphs and each of the two 200-site graphs relative to the pinned ledgers. The 200-site results are interval bounds only.

I used the final positive integer witnesses, their proposed dyadic endpoints and the public graph sources. I did not use the generator's reduced matrix, iteration scheme, code or eigenvalue estimates. This independently verifies the certificates, with no claim to an independent search for those vectors. The auxiliary O10 cluster has only the zero-magnetization check.

| Chain | Rows checked | Directed exchanges | Ground physical energy per site, binary64 | First field, approximate |
|---|---:|---:|---|---:|
| P8 control | 256 | 1,024 | `bfdd3570761035e8` | 0.5226743451 |
| P12 | 4,096 | 24,576 | `bfdcbb959b3109b0` | 0.3558475137 |
| P16 | 65,536 | 524,288 | `bfdc91b6231cc16d` | 0.2701896823 |
| O20 | 1,048,576 | 9,961,472 | `bfdbc8aea1bed582` | 0.1800946364 |
| P20 | 1,048,576 | 10,485,760 | `bfdc7e7933b5a3a2` | 0.2179455437 |
| P24 | 16,777,216 | 201,326,592 | `bfdc741030b653c0` | 0.1827210358 |
| O10 auxiliary | 252 | 1,260 | `bfdb405d69032d8f` | — |

## Sources and convention

The pre-claim research index was `2e14c342204fed7ac4148255093b8c90c0fb073c`. The read-only claim snapshot was `1a76a8afc45e739ef73ce92b083c08f92e28f5ef`. The GitHub comparison before the two complete replays showed only unrelated pyrochlore and electron-gas changes. Research pin `70050a3a` was unused. The lower CSV and upper register at the snapshot had Git blobs `75e7d67a48e442b6d6acbee36d7c83c2dd1d1c4e` and `821ae8e399c7d46a3c71818a2d1ef4267a422763`. Their previous raw bounds matched the pinned Spin114 rows and P8 control used here.

The driver checks both Spin114 graph streams against each other, a direct edge construction and the archived official main and pin metadata. The P8 official twins come from the P8 evidence archive. It compares source digests and canonical weighted graph digests where available. Numerical reference entries and timing data play no role. A preliminary metadata-only test exposed optional literature coverage and ED cost records. The driver drops both along with numerical rows before checking the model fields.

Sites are numbered from zero. Edges connect consecutive sites, plus the last-to-first bond for P, with unit coupling, no further neighbors and no seam sign. The archived P8 ED source uses Pauli matrices with no sign rule. The untransformed bond is
$$
X_iX_j+Y_iY_j+Z_iZ_j=4\,\mathbf S_i\cdot\mathbf S_j .
$$
Hence divide raw totals by four for physical totals or by $4N$ for physical energy per site.

## Direct proof for every checked sector

A set bit marks a down spin. A like pair contributes $+1$ diagonally. An unlike pair contributes $-1$ diagonally and $+2$ on the exchanged pair. Conjugate by the diagonal sign $(-1)^{\#\text{down on even sites}}$. Each exchanged pair changes its sign, including across the seam since $N$ is even. Call the conjugated symmetric matrix $A$. Its exchange entries are $-2$.

Expand each witness by reflection, cyclic shifts for P and bit complement. The complement goes to a separate sector except at half filling. Reject nonminimal representatives, overlaps between different input lines, nonpositive entries, uncovered states and incorrect row or exchange counts. The two magnetizations have identical ratios under complement. A given weight has $\binom Nk$ rows and each edge has $2\binom{N-2}{k-1}$ directed exchanges, zero for polarized states. The C++ loop visits every individual mask and forms each bond contribution directly. Symmetry serves only to compress storage.

For each strictly positive vector $v$, let $r_i=(Av)_i/v_i$. For every real vector $x$,
$$
x^TAx=\sum_i r_i x_i^2+
\sum_{i<j}(-A_{ij})v_iv_j(x_i/v_i-x_j/v_j)^2 .
$$
Expansion verifies the identity. It proves the lower bound $\min_i r_i$. Substituting $x=v$ gives a weighted mean at most $\max_i r_i$, proving the upper bound. The checker multiplies through by $2^{80}v_i$ to test the two proposed dyadics exactly. On each side it requires a row with scaled integer slack below $v_i$, so the integers really are the floor of the scaled minimum and ceiling of the scaled maximum. The maximum interval width over all 57 inputs is $4/2^{80}$ in raw units.

Adjacent exchanges connect every fixed-weight basis on a path. The ring contains the path. The lowest sector eigenvector is unique up to scale and strictly positive in the transformed basis by Perron–Frobenius applied to a sufficiently large scalar shift of $-A$. Thus unequal certified endpoints are strict. Indeed, the eigenvalue is the weighted mean of all $r_i$ using the products of the positive eigenvector and $v$ as weights. Equality at either endpoint forces all ratios to equal it, and then tightness would force the two integers to coincide.

## Spin and response

The check encloses all 106 magnetization sectors of the six finite chains. Write $E_m$ for the raw sector minimum at $m=\sum_i S_i^z=N/2-k$. Global reversal gives $E_m=E_{-m}$. In physical units with the term $-h\sum_i S_i^z$, the crossings for $m\ge0$ are
$$
h_m=(E_{m+1}-E_m)/4 .
$$
The driver subtracts opposite endpoints before dividing by four. It proves the 50 positive-field crossings strictly ordered within each graph by disjoint intervals, with $h_0>0$. Each difference of consecutive field-dependent energies is $h_m-h$, so no sector is skipped. At each crossing just the adjacent two sectors minimize the energy. Negative fields follow by reversal. All five periodic chains saturate at exactly $h=2$.

The zero-field ground state lies only in $m=0$ and is simple. Every coupling is rotationally invariant. A spin $S>0$ multiplet containing $m=0$ would have an equal-energy $m=1$ member, which is excluded. The ground state is therefore a singlet. The same reasoning shows sector minima at $m>0$ have spin $S=m$. The first crossing measures the lowest triplet energy relative to the singlet. This check does not order other singlet excitations. For auxiliary O10 only the zero sector is needed. Ten spin halves decompose into integer spins, each containing a zero-weight member, and each eigenspace is rotation invariant. Thus its complete zero-sector minimum gives the unrestricted minimum.

## Initial 200-site transfer

Write $L_n,U_n$ for the raw open-chain endpoints. On O200, ten 19-edge paths starting at $0,19,\ldots,171$ and one nine-edge path starting at 190 partition all 199 edges. Neighboring paths share a site. The lower operator inequalities still add, yielding $10L_{20}+L_{10}$. On P200 each bond occurs 19 times among the 200 cyclic translates of a 20-site path. This gives $200L_{20}/19$.

For either upper bound use the tensor product of ten normalized exact O20 ground states on disjoint blocks. Each block is a singlet, hence its one-site spin averages vanish. All nine or ten interblock bonds have zero expectation. This gives $10U_{20}$. The driver checks every edge multiplicity, the endpoint arithmetic and strict gains on both sides. The next appendix improves these bounds.

## Reproduction

Regenerate the witness directory with the companion generator. Set `INDEX` to the research-index checkout containing the public P8 and Spin114 proof archives, and `W` to the regenerated directory. Run here with Python 3.10 or newer, a C++17 compiler and GMP.

```sh
g++ -std=c++17 -pedantic -Wall -Wextra -O3 full_rows.cpp -lgmpxx -lgmp -o full_rows
python3 -B check.py "$INDEX" "$W" ./full_rows --control
python3 -B check.py "$INDEX" "$W" ./full_rows > replay.txt
cmp audit.txt replay.txt
python3 -B strong.py "$W" replay.txt > transfer.txt
cmp strong.txt transfer.txt
```

The control also rejects eight P8 mutations covering a bad edge, a missing orbit, a duplicate orbit, a nonminimal representative, zero and perturbed weights, a loose lower bound and an invalid collapsed interval.

The complete replay checked 454,583 representatives, 18,944,508 rows and 222,324,972 directed exchanges, including auxiliary O10. With GCC 14.2, GMP 6.3 and Python 3.12.16 the first replay took 23.84 seconds wall. After adding all-sector rounding output the second took 23.04 seconds wall, 22.99 CPU seconds, peak 77,448 KiB. Every preexisting output line was byte-identical. Both used the same final witness directory. The additional weighted and filtered pass took 1.41 seconds wall.

In [audit.txt](audit.txt) the `sector` columns after the graph are down-spin count, input representatives, full rows including the complement sector, directed exchanges, one tight mask for each side and the two signed raw numerators over $2^{80}$. The `words` rows give the graph and down-spin count followed by binary32 and binary64 words for each of raw total, physical total and physical per site, in that order. The `ground` lines repeat the six words for zero field. The driver decodes the candidate and both adjacent magnitudes as rationals and requires strict inclusion between midpoints. Exact zero uses positive zero. The `field` rows give graph, $m$, exact lower, exact upper and binary64 word. The `large` and `strong` rows give graph, raw lower and upper, then physical per-site lower and upper. The witness digest hashes, in sector output order, each filename, NUL and binary SHA-256 digest, with `.txt` before `.bounds`.

## Appendix — stronger 200-site bounds

[strong.py](strong.py) checks the supplementary weighted witness, edge counts, local matrix identities, and comparison to the preceding intervals. Its exact results are in [strong.txt](strong.txt). Both ends improve strictly on both graphs.

| Graph | Physical lower, approximate | Physical upper, approximate |
|---|---:|---:|
| O200 | −0.4473230360 | −0.4393159744 |
| P200 | −0.4460730360 | −0.4393159744 |

### Weighted lower

For the O20 auxiliary operator give bond $j$ (from site $j-1$ to site $j$) weight $\min(j,20-j)$ for $1\le j\le19$. All weights are positive and mirror symmetric. The same direct proof applies. Rotational symmetry places the global minimum in the zero sector. Python expands 46,508 representatives to exactly 184,756 distinct weight-ten states and checks 1,847,560 directed exchanges. The certified raw lower is
$$
L_*=-12261562248248/2^{36}.
$$
Summing over the 200 cyclic translations gives every P200 bond weight 100. Hence the P200 raw lower is $2L_*$. Removing the closing bond costs at most one in the lower inequality, since the bond's largest eigenvalue is 1. Thus the O200 lower is $2L_*-1$.

### Filtered upper

Start with the same product of ten O20 singlet ground states. On the nine seams joining successive blocks along the open path, apply the disjoint filters $F=I-B/6$, with $B=\boldsymbol\sigma\cdot\boldsymbol\sigma$ across that seam. The periodic closing bond remains unfiltered. For convenience use $K=6F$. With $R$ denoting the normalized partial trace over one external spin, exact two-site matrix multiplication gives
$$
B^2=3I-2B,\qquad R(K^2)=39I,\qquad R(KBK)=-42I,
$$
$$
R(K(X\otimes I)K)=35X+2\operatorname{tr}(X)I .
$$
The checker tests the last identity on all four matrix units. Exchange symmetry permits either end to be traced.

For the norm, contract a leaf block first. Only its one boundary spin meets the remaining path, and its reduced density matrix before that filter is $I/2$. The adjacent $K^2$ therefore contracts to $39I$ on the neighbor. Iteration proves the squared norm for the original product of $F$ filters is $(39/36)^9$. This argument does not assume that the two ends of the same singlet are independent.

For a seam observable, contract all other seams from the two outer leaves towards the chosen seam. Its normalized bond energy is $-42/39$. For an internal observable contract towards its block. A neighboring seam acts on a traceless boundary spin by $35/39$ after normalization and fixes the identity. Thus each seam affects exactly two internal bonds, each touching just one filtered site. No other internal bond changes. Since each initial bond is at least $-3$, the largest possible increase per affected internal bond is $3(1-35/39)$. The net energy decrease is at least
$$
42/39-2\cdot3(1-35/39)=6/13
$$
per seam.

For the closing bond on P200, the filtered state is still rotationally invariant since the filters commute with simultaneous spin rotations. Under the same alternating sign transformation the initial product can be chosen entrywise nonnegative and each transformed filter has nonnegative entries. The two outermost sites have opposite parity. Conjugation changes the sign of $X_0X_{199}$, a nonnegative permutation matrix before conjugation. Its expectation in the physical state is therefore nonpositive. By isotropy the expectation of the closing dot product is three times that value. The common raw upper is consequently $10U_{20}-54/13$. This proves a variational bound without evaluating a 200-site state numerically.

# Independent review of the extremal magnetization argument

**PASS.** The [result](RESULT.md) applies to finite, connected, bipartite spin-half graphs with positive edge weights and a uniform field in the strict range stated below. It does not require a staircase of adjacent magnetizations, a special choice of pure state at a crossing or a restriction on the shape of the cut.

## Field range and sector support

Use $S^z=1/2-n$ with $n=1$ for down. In physical spin units, relative to the polarized all-up energy, the one-down operator is $T=hI-\mathcal L_J/2$. The diagonal loss at a flipped site is half its weighted degree and the hop to a neighbor has amplitude $J_{ij}/2$. In the $k$-down sector one compresses the sum of $k$ copies of $T$ to symmetric wavefunctions vanishing at coincidences, then adds $\sum_{ij\in E} J_{ij}n_i n_j$, counting each edge once. Each permitted hop has multiplicity one in the normalized occupation basis. The extra term restores the double diagonal loss on adjacent down spins.

Thus $h_{\rm sat}=\lambda_{\max}(\mathcal L_J)/2$. The compression bound excludes lower energies than polarization for $h\ge h_{\rm sat}$, and a single flip beats the all-up energy for $h<h_{\rm sat}$. Reversal gives the other polarization. For $|h|<h_{\rm sat}$ every occupied ground sector has $1\le k\le N-1$. At either endpoint a polarized product ground state prevents a conclusion covering every ground state. For one isolated site the strict interval would be empty.

The sublattice sign change makes every permitted exchange entry strictly negative. Edge transpositions generate all permutations on a connected graph. Their action on $k$-subsets is transitive, since swaps between equal spins can be skipped. A sufficiently shifted negative of the transformed sector matrix is nonnegative and irreducible. Perron–Frobenius therefore gives a simple lowest state with no zero amplitudes on that sector. The gauge changes only signs. Each nonzero projection of a ground vector into a sector is a multiple of that sector's lowest state.

## Rank, genuine entanglement and mixtures

For any pure ground state take the smallest down count $k$ in its support. At a cut of sizes $a,b=N-a$ choose one row state per count
$$
\max(0,k-b)\le r\le\min(a,k)
$$
and one column state with $k-r$ downs for each such $r$. Order both lists by increasing $r$. Entry $(r,s)$ has total $k+r-s$. It vanishes for $r<s$, while every diagonal entry is nonzero by sector support. The determinant is a product of nonzero coefficients and is unaffected by any higher sectors. Its dimension is $1+\min(k,N-k,a,b)$. This proves a Schmidt rank bound at every cut simultaneously. The maximal occupied count works with the triangular orientation reversed.

For a ground density operator, all vectors in any pure-state ensemble lie in the ground space because the trace against its orthogonal complement vanishes term by term. Hence none can be a product across any cut, including ensembles whose cuts vary. This proves genuine multipartite entanglement. For the stronger mixed-state Schmidt number claim use the least $k$ with positive diagonal sector weight of the density operator. In every ensemble some component has nonzero projection to this sector and no component has a lower occupied sector. Apply the minor to this component before minimizing the maximal rank over ensembles. The same reasoning works for the highest occupied count. Thus the larger of the bounds evaluated at the two extremes also holds, implying the more conservative minimum over occupied counts in the manuscript. This step does not require every vector in the ensemble to have the density operator's extremal count.

## Local measurements and exact pair extraction

Fix distinct targets. Choose any one spectator outcome in the computational basis with $k-1$ downs, using the density operator's least occupied $k$. This is feasible also for $k=1$, $k=N-1$ or an empty spectator set when $N=2$. In the unnormalized postmeasurement two-qubit operator, row and column $00$ vanish by positivity and the absence of lower sectors. Its $01,10$ block is $zz^*$ with $z=(p,q)$ and $pq\ne0$, since the ground eigenspace in sector $k$ is one-dimensional and fully supported. Hence the outcome has positive probability. Coherences involving $11$ are unrestricted and harmless.

Partial transposition on one target gives a principal minor on $00,11$ of determinant $-|pq|^2$. For any bipartition separating the targets this is also a principal minor of the original partial transpose, taking identical spectator strings in both indices. Thus each nontrivial cut has a negative partial transpose. No claim about the unconditioned two-spin marginal follows.

For two independent copies retain this same spectator outcome in both. Each target locally projects its two spins onto the span of $01,10$. The only surviving pair strings in copy order are $(01,10)$ and $(10,01)$. All four entries in that two-dimensional block equal $|pq|^2$ by the rank-one formula. This is exactly a logical Bell pair after normalization, with unconditional success probability $2|pq|^2$. No external distillation criterion or assumption on matrix entries involving $11$ is needed. The probability is positive and need not be large.

## Balanced case and closing the chain

At zero field on a balanced graph, pair the two sublattices bijectively into singlets. The product can be made nonnegative in the matching gauge, hence it overlaps the unique lowest vector in the zero sector. Since total spin squared preserves that sector and commutes with the Hamiltonian, this simple vector has definite spin and the singlet overlap forces spin zero. Each integer-spin multiplet contains a zero-weight member, so the ground state is unique on the full space. An edge matching suffices, though the overlap only needs a bijection. At any balanced cut the rank bound becomes $N/2+1$. This lower-bounds the maximal bond dimension of an exact open-boundary MPS in any site order. For a periodic trace representation the two cut bonds give the corresponding bound on their product.

For this singlet, any spectator pattern leaves a pure pair with a single local down count. Only patterns with exactly one down on the pair contribute to average concurrence. Write their unnormalized amplitudes as $p_r,q_r$. Each pattern contributes $2|p_r q_r|$, including its probability weight. The phases of $p_r^*q_r$ are identical for all such patterns by the Marshall sign, determined solely by the two sublattices. Consequently the average is $2|\langle S_i^+S_j^-\rangle|=(4/3)|\langle\mathbf S_i\cdot\mathbf S_j\rangle|$ by isotropy. The correlation is strictly negative on opposite sublattices and strictly positive on the same sublattice. Every edge crosses the bipartition, so for unit couplings the average of these concurrences over edges is $-E_{\rm raw}/(3|E|)$. An upper certificate for the raw Pauli energy therefore gives a lower bound on that average.

In particular, sites 0 and 199 of O200 have opposite parity. Inserting the closing Pauli bond into the O200 ground state strictly lowers its expectation, so $E_{P200}<E_{O200}$ by variation. In raw Pauli units the [previous weighted certificate](../spin-phonon/chains/audit/strong.txt) therefore gives
$$
E_{O200}>-1532695281031/4294967296 .
$$
Compared with the old O200 lower $-1536990248327/4294967296$, this improves the certified endpoint by exactly 1 raw, or $1/800$ per site in physical units. This difference concerns certified endpoints, not the unknown energy difference between the two chains.

## Independent archive and geometry checks

I checked the Spin114 and Spin118 public archives against their pinned SHA-256 digests. Each embedded graph stream in Spin114 is byte-identical to the corresponding Spin118 target stream. The code checks the official source bytes, source identifiers and model fields, then reconstructs the edges without using the candidate state or published energy. It requires the two target outputs, the two positive-weight input edge lists and the generated canonical weighted graph to agree. The two Spin118 source copies can be archive hard links. Those are resolved from earlier archive members in memory. On the periodic rectangle and tilted squares one raw stream stores an extra zero-coupling edge family. It is excluded only after checking that its coefficient is exactly zero. Neither archive-format detail affects the physical graph.

| Spin114 Heisenberg family | Rows | Sites | Bonds |
|---|---:|---:|---:|
| Chains | 7 | 492 | 490 |
| Rectangles | 12 | 19,016 | 37,766 |
| Tilted squares | 2 | 78 | 156 |
| **Total** | **21** | **19,586** | **38,412** |

All 44 Spin114 Heisenberg graphs were tested for connectivity and two-colorability. Each of the other 23 contains a triangle. P8 is a separate control from Spin118 and excluded from these totals. Ambiguous square 50 has no literal graph claim. For the 21 positive cases and P8, the checker verifies that the two color classes balance and constructs an actual perfect edge matching. The largest balanced-cut floor is 4,097 for the 8,192-site cylinder.

For a tilted square with period matrix $P$ the keys are $\operatorname{adj}(P)x\bmod N$, with $\det P=N$. Equal keys are precisely the same lattice coset. The test uses period pairs $(1,7),(-5,3)$ and $(6,2),(-2,6)$, checks both archived specifications, and generates both positive coordinate steps. Even coordinate sums of each period make parity well defined. Translation by one horizontal step maps the even color class bijectively to the odd class.

A connected bipartite regular graph of degree $d$ has largest Laplacian eigenvalue $2d$ by the alternating vector and the maximum absolute row sum. This gives saturation 2 on even rings and 4 on both tilted squares and the periodic rectangle. For the open length-$L$ factor, modes $\cos(\pi j(i+1/2)/L)$ give the path eigenvalues $2-2\cos(\pi j/L)$ for $0\le j<L$. A cylinder is a Cartesian product of an even ring with this path. Its Laplacian is the sum on the two factors and its saturation field is $3+\cos(\pi/L)$. A chain with open ends has $1+\cos(\pi/L)$.

To regenerate [independent.csv](independent.csv) from a full research-index checkout, run the following with Python 3.10 or newer. The optional second argument to [independent.py](independent.py) overrides only the path to the pinned Spin118 archive. The same digest is required. The checker also verifies the O200 transfer arithmetic, charge-minor counts through 40 sites and the two-copy projection support.

```sh
python3 -B independent.py "$INDEX" > replay.csv
cmp independent.csv replay.csv
```

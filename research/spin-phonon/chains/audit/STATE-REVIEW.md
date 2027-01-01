# Independent review of the field and entanglement arguments

**PASS.** I checked [STATE.md](../STATE.md) against the [integer sector replay](audit.txt), including the two large chains where the scope is different. The sector replay proves that the six chains through 24 sites visit every magnetization in order. No corresponding assumption about the intervening 200-site sectors is necessary. I matched all 50 rows of [fields.csv](../fields.csv) to the replay, including exact endpoints, binary64 words and the displayed decimals rounded back to binary64. The four rational endpoints of every row in [bounds.csv](../bounds.csv) agree with the replay and the [stronger transfer](strong.txt).

## Ground spaces at and between crossings

In the alternating sign gauge, the off-diagonal matrix elements are negative on the edges of the configuration graph. The edge transpositions on a connected graph generate all permutations, hence this graph is connected in every fixed-weight sector. Its sector minimum is simple with a strictly positive gauge-transformed vector, even if there is a degeneracy between sectors. The field term is scalar within each sector.

For $0<k<N$ and any distinct $i,j$, at least one weight-$k$ configuration permits the exchange $S_i^+ S_j^-$. Every nonzero entry of this operator in the transformed basis has the same sign, determined solely by the sublattices of $i,j$. Its expectation in the sector ground vector is strictly of that sign. This also applies to pairs far apart or on the same sublattice. Between two different magnetizations the operator has zero matrix elements. Hence arbitrary complex superpositions across a crossing retain the strict sign provided at least one nonsaturated sector has nonzero weight.

Suppose such a pure ground state factored over two nonempty subsets. The largest occupied magnetization of the product is the sum of the two largest occupied magnetizations of its factors, and likewise for the smallest. Each extreme projection contains a nonzero tensor product. Consequently the occupied widths add. Each nonzero width is at least one, so total width at most one forces one factor to have definite magnetization. Its single-spin raising and lowering expectations vanish. A pair straddling the cut would then have zero exchange expectation, a contradiction. This proof does not need the subsets to be connected.

For a density matrix supported on the ground space, its trace against the complementary projector is zero. Every pure component of positive weight in any decomposition must therefore lie in the ground space. This excludes mixtures even when the bipartition may vary between components. At the saturation field itself a polarized product belongs to the ground space, so the strict field restriction is necessary.

## The two 200-site chains

At zero field, pair sites $(0,1),(2,3),\ldots,(198,199)$ into singlets. Choosing a common overall sign makes the nonzero amplitudes of this product positive after the same gauge change. Its inner product with the unique zero-magnetization lowest vector is nonzero. Since total spin squared preserves that sector and commutes with the Hamiltonian, simplicity makes the vector a spin eigenstate. Its singlet overlap forces spin zero. Every spin multiplet here has integer spin and thus contributes a zero-weight vector. A lower energy anywhere, or another ground multiplet, would contradict the zero-weight result. The strict exchange argument proves genuine multipartite entanglement of this unique ground state for both boundaries. This does not settle general nonzero fields for the two large chains.

## Saturation and independent endpoint check

Subtracting the all-up energy, a single occupied site gains $h$ and loses half its weighted degree. A hop across an edge of weight $J$ has amplitude $J/2$. Two adjacent occupied sites require an additional $+J$ because their bond is parallel again. On normalized symmetric sums of distinct-site tuples, a permitted hop contributes once for each ordering and the normalization cancels this multiplicity. Therefore compression of the sum of the one-particle operators gives exactly the hopping and one-body terms. The remaining interaction is positive. This bounds each $k$-particle energy difference below by $k(h-\lambda_{\max}/2)$, attained in the one-particle sector. Spin reversal supplies the negative-field counterpart.

For an even ring the alternating eigenvector attains Laplacian eigenvalue 4 and the absolute row-sum norm is 4. All five periodic last crossings in the replay equal 2 exactly. On the path the cosine modes obey the two endpoint equations by reflection at the half-step beyond either end. The $N$ distinct eigenvalues give the entire spectrum and the saturation field is $1+\cos(\pi/N)$.

I also checked the open endpoints without trigonometric evaluations. At a rational field $a/b$ with $b>0$, the leading minors of $2aI-b\mathcal L$ start with 1 and $2a-b$. The tridiagonal recurrence below checks that at the lower endpoint only the last minor is negative, while at the upper endpoint all are positive. Thus the largest Laplacian eigenvalue divided by two lies strictly between the endpoints. For O20 the inputs below are precisely the last crossing interval in the replay, with a common denominator. For O200 this gives a separate strict dyadic bracket for the saturation field.

```python
def signs(n, a, b):
    p, q = 1, 2*a - b
    assert q > 0
    for i in range(2, n + 1):
        d = 1 if i == n else 2
        p, q = q, (2*a - d*b)*q - b*b*p
        if i < n:
            assert q > 0
    return q

for n, a, b in [(20, 9611871025169676269620680, 2**82),
                (200, 36891212418381287625, 2**64)]:
    assert signs(n, a, b) < 0 < signs(n, a+1, b)
```

Finally, the separated staggered sine packets in the infinite-chain argument have density tending to $1/(m+1)$ packets per site at fixed $m$. End buffers cost only a bounded number of sites. Each packet has exactly one flipped spin, and a fixed up spin on each intervening site eliminates cross-packet repulsion and hopping expectation. The energy density relative to polarization is at most $(h-1-\cos(\pi/(m+1)))/(m+1)<0$ for the specified choice of $m$. The finite lower bound for $h\ge2$ proves the other direction. This establishes an energy-density threshold only.

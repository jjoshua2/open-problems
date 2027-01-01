# General Hubbard singlet-star charge-tail theorem and finite kinetic fraction

For a simple bipartite graph with an even number N of sites, a perfect matching, maximum degree z≥1, real unit-magnitude signed nearest-neighbor hopping (t=1), half filling, and fixed finite U≥0, all balanced-population ground states or full fixed-N absolute ground states satisfy the following. This does not assume the result for arbitrary spin-polarized constrained states, doping, non-bipartite/frustrated geometry or arbitrary longer-range hops.

Let D count doublons and let c=(sqrt(U²+16)−U)/4>0. Set C=z(z+1) and α=c²/(32C). Then for any integer 0≤m≤floor(αN),

`Pr(D≤m) ≤ 4^{−(floor(αN)−m)}.`

The charge-sector coupling norm obeys `||P_{m+1} K P_m||²≤z(z+1)N(m+1)`, improving the matched coarse coefficient 2z². For degree-four square lattices the explicit exponent coefficient α is **8/5 times larger**, and for degree-two chains it is **4/3 times larger**, holding the same original base4 recurrence fixed. The original chain coarse coefficient C=8 gives exactly its published α=c²/256. Orthogonality also gives the separately valid **base5** recurrence with the same α (valid for both old and new coefficients; not counted as the coefficient gain).

For a sequence of increasing N and uniform bounded z at fixed U, the probability that D/N is below α−ε tends to zero exponentially for fixed 0<ε<α. Hence a positive lower limit in probability and in expectation, not convergence to a known density, a phase, or a prediction of the actual tail. The conservative rate can be vacuous for small N. The prior no-doublon coherent kinetic fraction f0≤2Pr(D=0) also decays.

Both signed kinetic components (preserving and changing D) have nonpositive ground expectation: the bipartite onsite sign gauge flips the preserving term only, and parity of D flips the changing term only. These identities do not require favorable signs in the wavefunction or the unproved adjacent-defect hypothesis.

## Separate finite physical event
For literal periodic 6×6 Hubbard fixed18+18 U/t=4, the independently certified U2 lower−41.849568t and U4 upper−30.0625093822t bind the expectation d=<D>≤58935293089/10000000000 via the variational concavity inequality E2≤E4−2d. Using the exact signed preserving bound |<K_pres>|≤8d, we obtain
`f_change=<K_change>/<K> ≥ 32441960733/268183133089 = .12096942995379847...`.
Thus **at least 12.097% of the signed kinetic ground expectation comes from hops changing D**, passing the fixed .10 gate. It is a coherent signed energy contribution, not a probability of a hop or a new ground-energy endpoint.

## Method and exact controls
The key is that each output charge block has at most z(m+1) reverse hole/double adjacency channels; each already contains both spin amplitudes. Vector Cauchy within each output block, and the two oriented local singlet Grams 2Π each, yield 4Π per single-single bond. The central-spin star bound ΣΠ≤(k+1)/2 gives Σ4Π≤(z+1)(N−2m). Perfect matching dimer product gives E≤−cN. The compressed ground equation yields restricted positive gap N(c−2zα−2sqrt(Cα))≥2N sqrt(Cα), using the uniform margin25c/32<c. Orthogonal charge sectors give the recursion and the separate stronger base5. The full proof is [THEOREM.md](THEOREM.md), with source scope, floor indices, dimer charge selection and sign controls.

Independent exact author and blind peer agreed on the full theorem, both local oriented singlet Grams, every one of 62 exact star pivots, generic signed graph/dimer/floor/denominator/negative controls, all prior source hashes and exact optional finite fractions. Fresh official P36 U2/U4 main/pin blob twins 1c47fa790fd124792a7ecf2c6bc18647e31ad052 / 302888552fcf444889479aa0fd84575a694c00e4. Author single target exit0 inclusive147.484s, independent sole scalar exit0 .001197s actual arithmetic, peak12032KiB; independent result frozen before author access. No new electronic solver, retuning or target repeat. [Independent full comparison](PEER-FINAL-COMPARE.md). Review and both actual exact receipts include separate base5 attribution. No claim of a new energy, phase or arbitrary spin sector.

## Reproduction
Verify TRANSPORT.sha256 and extract author.tar.zst into an empty directory with tar --zstd; validate its PRELOCK, PRECOMPARE, FINAL-INDEPENDENT manifests. The portable peer.py differs only by source-directory and replay-deadline parameterization from exact original source a22dd6481007bac131091bbf29d2ee334965dc1f942bf81e185fbb362f6a3953. Run with its pinned author archive sources/ under one CPU and hard AS/RSS128MiB, e.g. HUBBARD_PINNED_SOURCES=author/sources taskset -c <available-CPU> prlimit --as=134217728:134217728 -- python3 -B peer.py actual ROOT-AUTHORIZED-FROZEN-PRELOCK. Published receipt excerpts remove only private storage references and record original exact hashes; actual scalar output is retained. Both source-independent theorem proof and named finite ratio are independently checked.

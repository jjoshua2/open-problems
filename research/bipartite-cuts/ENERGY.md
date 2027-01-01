# Finite Heisenberg transfers from an even periodic direction

January 1, 2027. [Fourteen two-sided certificates](results.csv) and [fourteen additional square lowers](lower/square-replay.csv). Raw energies are Pauli totals, or $4N$ times physical spin energy per site. All $J=1$. These are proof improvements. The last column of the two-sided sheet compares to pre-existing numerical references **after** certification. All differences there are positive.

## A direction that can be lengthened

Consider an even ring of $2n\ge4$ identical columns. Each column has a time-reversal invariant Hamiltonian $C$. Between consecutive columns take $\sum_{y,a}J_{ya}S^a_{x,y} S^a_{x+1,y}$ with $J_{ya}\ge0$ and identical sites facing one another, $a=X,Y,Z$. Then **ground energy per column is nondecreasing in even length**. Neither divisibility nor a thermodynamic limit is needed.

For fixed inverse temperature $\beta$ take $m$ steps of size $\delta=\beta/m$. At each step apply all $e^{-\delta C}$, then multiply the factors $I-\delta J_{ya}S^a_{x,y}S^a_{x+1,y}$ in a common order of slots $(y,a)$ across the ring. At fixed slot all bonds commute. For each finite ring the step is $I-\delta H+O(\delta^2)$ in operator norm. The trace of its $m$th power converges to the partition function.

Expand each bond history as bits for choosing its interaction term. Split the coefficient into $\sqrt{\delta J_{ya}}$ at the even endpoint and its negative at the odd endpoint. At one even column the trace $K_{uv}$ for incoming and outgoing histories is symmetric in $u,v$ because the two factors contributed in the same slot are identical. At an odd column time reversal flips all spins, preserves the ordered products and $C$, and conjugates the trace. Thus the odd matrix is $\bar K=K^\dagger$. The same finite $K$ serves every length at fixed $\beta,m$. The trace around the ring is

$$
 Z_m(2n)={\rm tr}\,(K K^\dagger)^n,\qquad
 Z_m(2n)^{1/(2n)}=\|\sigma(K)\|_{2n}.
$$

The unnormalized norm of the singular values is nonincreasing in $n$. First send $m$ to infinity at fixed compared sizes. Taking $-\beta^{-1}\log$ and then $\beta\to\infty$ proves the claim. The same reasoning orders the free energies per column at every positive temperature. It gives no ordering of thermal **internal** energies.

Apply once along each axis to rectangular periodic tori. For a cylinder twirl its ground density by global spin rotations. Two independent copies joined into a torus of double open length have zero expected seam cost because each spin mean vanishes. Its per-site lower bound applies to the cylinder. A separate Marshall argument works here too, since the open cylinder is a matched bipartite graph and each closure edge joins opposite colors. [Independent review](lower/LOWER-REVIEW.md) checks both routes.

| Square source side | Physical lower per site | Used for |
|---|---:|---|
| 4 | −44913932833723/64000000000000 | 6 by 8 torus and 6 by 6 square |
| 8 | −676490113507/1000000000000 | 8 by 16 cylinder |
| 10 | −16875532787/25000000000 | Cylinders of widths 10 to 20 in the sheet |
| 24 | −673614403/1000000000 | Widths 24 and 32, and seven larger squares |
| 48 | −673599901/1000000000 | Widths 48 and 64, and six larger squares |

Sources are the [Marshall bracket](../certified-Heisenberg-square16-P-Marshall-exact-bracket/README.md), [strict replays of the original Claude SOS-W witnesses](../sosw-rpc-strict-replay19/README.md), and [finite path certificates crediting FMP-engineer and collaborators](../certified-square-heisenberg-finite-path/finite_manifest.md). These verified inputs are reused. The [supplemental check](lower/SQUARE-REVIEW.md) reconstructs each ordinary torus with the pinned model code. Metadata receipts contain the official file's Git identifier and the exact geometry fields from [QMBL](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/05ae8fd7ab5a4e4baf336d4f658590397ecec1fc/data/Heisenberg). The replay reads the extracts without re-downloading full upstream files.

## A different lower bound for tilted periods

Do not lengthen the axes on tilted P38 or P40. Instead translate a weighted open 4 by 4 patch from each vertex. Along a row the three horizontal weights are $(53,86,53)$ on the two outside rows and $(523,1000,523)$ on the inner rows. Transpose for vertical edges. Each whole-graph edge receives weight $W=4476$. Both implementations check injectivity at all origins and equality of the weighted edge multiset.

The [integer witness](lower/patch.txt) has a header with the four weights and signed lower numerator, then positive amplitudes in increasing 16-bit weight-eight mask order. Use the [Marshall positive-vector identity](../spin-phonon/chains/audit/REVIEW.md) in zero magnetization. Every multiplet contains this sector. The weighted raw operator is bounded below by $-127614377124078/10^{10}$. Sum over the $N$ translated operators and divide by $4NW$ for the physical lower per site. The uniform patch estimate of about −0.76577 loses to the previous −0.75. [Optimizing four symmetry classes](lower/search.log) and then certifying rounded weights gives about −0.712770203. The same patch works on rectangles but loses to the periodic transfer. The local check uses no eigensolver convergence assumption.

## Independent upper and state checks

The [trial proof](upper/RESULT.md) gives a staged comparison against the exact archived monomer energy and an optimized partial-singlet matching. The final integer patch states beat both controls on each graph. The [independent coordinator check](certify.py) uses the B graph stream, reconstructs all site assignments, and evaluates $2\,{\rm Swap}-I$ on each internal edge as one minus twice the sum of squared differences of swapped amplitudes over **unordered** pairs, divided by the norm squared. Between blocks only the product of the two longitudinal expectations survives. The two upper calculations agree exactly.

For a two-spin pure state the overlap bound against the singlet follows directly from its two Schmidt terms. For a mixed marginal apply the pure inequality in each decomposition and concavity of the upper hemisphere over the Bloch ball. This verifies the internal-edge inequality in the trial proof. Repeating the charge optimization with the quadratic maximum capped at one in its argument checks all degree patterns of the two-vertex and three-vertex connected blocks. Disconnected pieces can be counted separately as their internal edges are disjoint. The floor extends to mixtures. The trial beats it by more than **0.03153 J/site** on every graph. Thus even a state within that energy density of the ground has entanglement depth at least four. Unlike the [ground-space theorem](RESULT.md), this conclusion tolerates energy error. The zero-field ground states also allow **mean concurrence above 0.4099** when one chooses a uniform random edge and measures the other spins in the Z basis. This is an average over edges and all spectator outcomes.

## Reproduce

From a complete checkout of this evidence revision run `sh replay.sh` in this folder. With a shallow clone give the path to the pre-transfer CSV at `a007e337192819bb690869eadab9cbc5bb564d03` as its sole argument. Use Python 3.12 and the bundled verifier dependencies for geometry. The script checks all hashes, matched graphs, the saturation and Bell controls, the original upper contraction, the depth floors, both sets of lower calculations, and the combined sheet. The optional search scripts are outside that trust path. The complete repeat took about 12 seconds wall on the test host. These are independent AI reviews and exact computational cross-checks. There is no stochastic verification, human peer review or leaderboard submission.

# Entanglement through the entire field interval on connected bipartite magnets

January 1, 2027. Consider spin one half with

$$
 H(h)=\sum_{ij\in E}J_{ij}\mathbf S_i\cdot\mathbf S_j-h\sum_i S_i^z,\quad J_{ij}>0
$$

on a finite connected bipartite graph of $N\ge2$ vertices. Each edge occurs once. Let $\mathcal L_J$ be its weighted Laplacian.

**Theorem.** For $|h|<h_*=\lambda_{\max}(\mathcal L_J)/2$, every ground density operator is genuinely $N$-partite entangled. It has negative partial transpose at every cut. For any chosen pair of distinct spins, local measurements on two independent copies can produce an exact Bell pair with strictly positive probability. No simplicity of the global ground state, count of simultaneous crossings, or bound on jumps in magnetization is required. The field restriction is sharp for a claim about every ground state.

## Extremal sector and rank

With $k$ down spins, $h$ contributes a scalar. Relative to the all-up energy, the one-down operator is $hI-\mathcal L_J/2$. For $k$ spins down, sum this operator on $k$ coordinates and compress to symmetric tuples of distinct sites. The remaining term is the positive repulsion $\sum_{ij}J_{ij}n_i n_j$, as follows by inserting $S_i^z=1/2-n_i$. Thus the all-up vector minimizes for $h\ge h_*$. One flip strictly beats it below $h_*$. Reversing spins treats the other polarization. See [the earlier saturation proof](../spin-phonon/chains/STATE.md) and [check](../spin-phonon/chains/audit/STATE-REVIEW.md).

In each sector, multiply the basis by $(-1)^{k_A}$ with $k_A$ the down count on one color class. Off-diagonal exchanges are then negative. Edge transpositions generate all permutations, hence the fixed-weight configuration graph is connected. Perron–Frobenius after a scalar shift gives a simple lowest vector with **all** coefficients nonzero and positive in this gauge.

Let $\psi$ be any pure ground vector and take the least occupied $k$, so $1\le k<N$. Its projection is a nonzero multiple of that sector vector. Across any cut of size $a$ versus $N-a$, the coefficient matrix has a nonzero entry for every configuration pair of total charge $k$, and zero entries below total $k$. Choose one row of each weight

$$
 \max(0,k-N+a)\le j\le\min(k,a)
$$

and one corresponding column of weight $k-j$, ordering both by increasing $j$. This minor is triangular with nonzero diagonal. Its size gives

$$
 {\rm rank}_{\rm Schmidt}(\psi)\ge1+\min(k,N-k,a,N-a).
$$

Equivalently, the extremal charge of a product would project to a product, impossible here. Every pure state in a decomposition of a ground density matrix lies in its support by positivity. This excludes all biseparable mixtures, even with different cuts in different terms. The same rank lower bound with the minimum over occupied sectors holds for the mixed-state Schmidt number at that cut.

## Assisted pair protocol, including mixed crossings

Now $k$ is the least charge with positive diagonal weight in the density matrix. Fix any target pair. Have all other parties measure $S^z$ and select one specified pattern with $k-1$ down spins. In the unnormalized two-qubit matrix the 00 diagonal vanishes, hence so does its entire row and column. The 01,10 principal block is $zz^\dagger$ with $z=(p,q)$ and $pq\ne0$ since the original $k$ sector has rank one and full support. Coherences with 11 are harmless.

After partial transposition the 00,11 minor has determinant $-|pq|^2$. This also witnesses negative partial transpose of the input across any cut separating the two targets, since conditioning on local basis values preserves positivity of a positive partial transpose. The unconditional two-spin reduced state need not be entangled.

On two copies select the same pattern in both. Each target retains the local subspace spanned by 01 and 10 across its two copies. The only surviving global strings are $01\otimes10$ and $10\otimes01$ in copy order. Every entry in this two-by-two block is $|pq|^2$. The result is a logical Bell pair with total probability $2|pq|^2$. No useful uniform lower bound on that probability is implied.

## Zero field, exact representations and a stronger open-chain lower bound

For the matched graphs below the product of singlets on a perfect matching is nonnegative up to an overall sign in the alternating gauge. Its overlap with the sector minimum at $k=N/2$ is nonzero. Simplicity and rotational invariance force this minimum to be a singlet. Every spin multiplet includes this sector since $N$ is even. The ground state is unique. At a balanced cut the rank bound is $N/2+1$. An exact open-boundary matrix product state in any ordering requires at least this bond dimension somewhere. A periodic trace representation with maximum bond dimension $D$ obeys $D^2\ge N/2+1$. These are exact representation bounds and give no error guarantee for truncation.

For any $i\ne j$, exchange $\langle S_i^+ S_j^-\rangle$ has strict sign according to the two colors. Indeed each allowed exchange contributes a nonzero product with the same gauge sign. Rotational symmetry gives $\langle\mathbf S_i\cdot\mathbf S_j\rangle=(3/2)\langle S_i^+S_j^-\rangle$. At zero field the average pure-state concurrence after the spectator measurements, over **all** outcomes, is twice the absolute exchange. Only one-down pair outcomes contribute, each with unnormalized concurrence $2|pq|$, and the common sign removes cancellation. Thus this protocol achieves $4|\langle\mathbf S_i\cdot\mathbf S_j\rangle|/3$. For unit edges, averaging over edges gives $-E_{\rm raw}/(3|E|)$, lower bounded by replacing the raw Pauli total with any upper certificate.

In particular, the O200 end spins have opposite colors. Adding their bond in the O200 singlet strictly lowers its expectation. By the variational principle $E_{\rm O200}>E_{\rm P200}$, so [the certified periodic lower](../spin-phonon/chains/bounds.csv) of $-1532695281031/4294967296$ raw transfers intact, improving the earlier open lower by one raw unit, $1/800$ per physical site. This does not assert that the true energy difference is one.

## Literal graphs

[Independent graph table](independent.csv) includes 21 Spin114 graphs and the P8 control. Rings saturate at 2 and open chains at $1+\cos(\pi/N)$. Both tilted squares and the 6 by 8 torus are bipartite regular graphs of degree four, so the alternating vector attains the Laplacian bound 8 and $h_*=4$. A cylinder with even periodic circumference and open length $L$ has $h_*=3+\cos(\pi/L)$ by the Cartesian sum of Laplacians. This covers the 64 by 128 cylinder, with rank at least **4097 at every balanced cut** at zero field. No thermodynamic entanglement conclusion follows from finite strict signs.

[Energy transfers](ENERGY.md) · [Independent state review](REVIEW.md)

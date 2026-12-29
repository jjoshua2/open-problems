# A polynomial continuation for a two-row correction

The second star fit missed three thresholds. On a point near a spatial zero, the last finite-difference kinetic error was −.294 µHa/e (limit .05). The worst log-Hessian error was .00510 and [direct signed AD](data/star2signed.json) missed by .000214 (limit .0001). This is the same one of ten input points, its exchanged copy, a translation and a wrap. The kinetic prefactor times the log-gradient norm squared is $4.50\times10^8$ µHa/e there. Can we distinguish a failure of the numerator from dividing by a small amplitude?

## Avoid the pole at a simple determinant zero

For the one polarized determinant $M$, the original model uses matrices $D_a$ of orbital slopes and a pair tensor $W_{ijab}$. Define
$$
 Q(X,Y)=\tfrac12\sum_{ijab}W_{ijab}
 (X_{aii}Y_{bjj}-X_{aij}Y_{bji}).
$$
Then the signed wavefunction is $e^U\det M [1+Q(DM^{-1},DM^{-1})]$. The second term is a weighted sum of determinants with rows $i,j$ replaced by the corresponding rows of $D_a,D_b$. Each same-row term vanishes. This polynomial still makes sense at singular $M$.

At the evaluation point choose a fixed rank-one shift $uv^\top$ along the weakest left and right singular vectors of $M$. Use half or twice the largest singular value as its scale. Hold the two vectors fixed during differentiation. Put
$$A=M+uv^\top,\quad d=1-v^\top A^{-1}u,\quad H=DA^{-1},\quad J=(Hu)(v^\top A^{-1}).$$
The determinant lemma gives $\det M=d\det A$ and the inverse update gives $DM^{-1}=H+J/d$. The potentially singular term $Q(J,J)$ vanishes entrywise since the final index is an outer factor. Hence the exact result through one rank loss is
$$
 \psi=e^U\det A\,\{d[1+Q(H,H)]+Q(H,J)+Q(J,H)\}.
$$
It has no division by $d$. Require nonsingular $A$. This is not a treatment of multiple simultaneous rank losses, and a zero of the full state still causes a local-energy pole.

## Checks and decision

[Code](pole21.py) computes the fields directly from the pinned evaluator up to its determinant operations, then applies the different contraction. A four-particle polynomial check differentiates a literal signed sum over permutations after replacing both rows. It includes an exactly singular matrix, offsets ±1e−13 and three ordinary offsets, with varying slopes and tensors. The value and first two derivatives agree at all six points. Fixed normalization during forward AD lets the two implementations compare $-K\Delta\psi/\psi_{\rm native}$ before division by the new amplitude. Here $K=500000/21$ for derivatives in bohr.

On [star2](data/star2pole.json), the two choices of shift agree within .00000057 µHa/e. The numerator error reaches .0000474 on the native scale. The amplitude ratio differs from one by up to $3.71\times10^{-9}$. At the original point the latter change times the native kinetic energy of 54,021 accounts for .000200 of the .000205 local-energy error. Keep the failure. Do not sample star2. No fresh gain from another star training seed can be claimed.

The frozen [star](data/starpole.json), [regular](data/regularpole.json) and [regular2](data/regular2pole.json) pass both choices of the shift on all 19 points. The check is diagnostic. Scoring uses the original unmodified evaluator.

# Fourteen Heisenberg patch certificates and energy witnesses for entanglement depth

[Exact energies](results.csv) improve the [Spin114](../../certified-Spin114-fixed-product-dimer-uppers/RESULT.md) upper on all 12 rectangles and both tilted periodic squares. They are between −0.623186 and −0.612212 in physical spin-dot units per site. [Depth witnesses](depth.csv) put **every ground state outside the convex hull of products of blocks of at most three spins** on every graph, with a safety margin exceeding 0.03153 per site. The energy inequality also applies to mixed states, arbitrary partitions and nonadjacent blocks. It proves depth at least four. It does not characterize the exact ground energy or establish a gap to the first excited state.

Preclaim a007e337192819bb690869eadab9cbc5bb564d03, claims/X-bipartite-cover-dimer-transfer.md at 883b697423e42dfe6d5a14b65fe9ad1291c16738. Research pin 70050a3a unused. The checker reads literal unit-coupling edges from A/TARGET.jsonl in the archived Spin114 split proof, verifies its archive and graph digests, checks the source blob IDs, degrees, connectivity, bipartition and volume, and recovers the earlier staggered product energy −M for M edges. No inference from seam counts, external estimates or sampling is required.

## Trial and controls

Raw totals use the sum of Pauli dot products. Divide by 4N for physical spin-dot per site. On a perfect matching, orient every pair from the positive to the negative color. A normalized pair proportional to $|01\rangle-t|10\rangle$ has energy $-1-2s$ where $s=2t/(1+t^2)$, and opposite longitudinal means of squared magnitude $1-s^2$. The resulting total for $D=N/2$ pairs is $-M-2Ds+(M-D)s^2$. The minimum on this family is $-M-D^2/(M-D)$, since $s=D/(M-D)\le 1$. Rectangles admit consecutive pairs in the long direction, while the regular bipartite tilted graphs satisfy Hall's condition by edge counting. This dimer control is included separately in the exact table.

The actual trial is a tensor product of real, integer-amplitude, zero-magnetization blocks. Rectangles use 4×4 blocks with two rows of 3×4 blocks where the short dimension leaves remainder two. The tilted graphs use three balanced groups of size 12 or 14 chosen by a deterministic sweep favoring many internal edges. For proposals, each block is solved numerically in its half-down sector with the internal Heisenberg interactions and a staggered field of magnitude 0.81 per outgoing edge. Distinct boundary types may use different vectors. Rounding to integers after scaling by ten million freezes a trial. The field is absent from the physical energy.

The [compressed witness](witness.json.gz.b64) decodes from base64, then gzip, into JSON. Each blocks entry lists a vector label and the exact ordered vertex list. In vectors, amplitudes follow increasing integers with exactly half their bits set, bit i denoting down at the ith listed vertex. No other signs, permutations or flips apply. Each vector is divided by the square root of its sum of squares. For an internal edge add $+1$ diagonally on parallel spins and $-1$ diagonally plus a swap of weight 2 on opposite spins. For a crossing edge multiply the two one-site Z means. The X and Y means vanish because a single flip leaves the local magnetization sector. All graph bonds are consumed once. All ratios are exact and independent of solver convergence or proposal precision.

## Proof of the depth thresholds

Consider a product over blocks. Write $r_i$ for the norm of the local Bloch vector, $d_i$ for the degree, and $k_i$ for the degree within its block. Every edge joining distinct blocks has expectation at least $-(r_i^2+r_j^2)/2$. Compared with the reference −1 per bond, this supplies a credit of $(d_i-k_i)(1-r_i^2)/2$ at site i.

For any two-qubit state, the Pauli dot expectation is at least

$$
-1-2\min\{\sqrt{1-r_i^2},\sqrt{1-r_j^2}\}.
$$

Indeed the operator equals identity minus four times the singlet projector. For a pure two-qubit state with Schmidt coefficients a,b, the singlet overlap in absolute value is at most $(a+b)/\sqrt 2$ by the triangle inequality on its two product terms. Since $2ab=\sqrt{1-r_i^2}$, this proves the bound on either site. For a mixed marginal, average the pure bounds using concavity of the upper hemisphere $v\mapsto\sqrt{1-|v|^2}$ of the Bloch ball, separately for i and j.

Divide each site’s credit with positive internal degree equally over its internal edges, discarding unused credits. Writing s for the minimum in the displayed inequality, each such edge can lower the reference by at most

$$
\max_{s\in\mathbb R}\left[2s-\tfrac12\left(\frac{d_i-k_i}{k_i}+\frac{d_j-k_j}{k_j}\right)s^2\right]
=\frac{2}{(d_i-k_i)/k_i+(d_j-k_j)/k_j}.
$$

For blocks of size at most two, each internal bond has both k equal to one and the loss is at most the sum of endpoint charges $c_2(d)=1/[2(d-1)]$. For size at most three, bipartiteness ensures the only additional connected shape is a path with k values 1,2,1. For these graphs $d\in\{3,4\}$. Use $c_3(3)=8/15$ and $c_3(4)=1/3$. [depth.py](depth.py) checks all four ordered pair and eight ordered path degree assignments exactly, verifying that the sum of the edge losses never exceeds the sum of the charges. Isolated sites require no charge. Thus the raw floor for b-producible states is

$$
F_b=-M-\sum_i c_b(d_i),\qquad b=2,3.
$$

The same floor holds for convex mixtures by linearity. [depth.csv](depth.csv) reports both raw floors and $(F_3-U)/(4N)$ for the certified raw trial U. The two floors are restricted to these classes of states. Neither can be substituted for a full-Hamiltonian lower bound.

## Replay

From this directory, set INDEX to the preclaim checkout including all 13 parts of the Spin114 archive. Standard-library Python 3.12 suffices.

```sh
python controls.py
python verify.py "$INDEX" | cmp - results.csv
python depth.py "$INDEX" | cmp - depth.csv
```

Optional proposal reproduction in a scratch copy uses NumPy 2.3.5 and SciPy 1.17.0 with `OPENBLAS_NUM_THREADS=1 python propose.py "$INDEX"`. This regenerates both binary and base64 files. Numerical rounding may vary across builds. The certified input is the archived base64 file. [Proposal log](propose.log) and [exact replay timing](timing.log) cover a single CPU lane. The next test is a self-consistent set of incident boundary magnetizations in place of 0.81, retaining exact evaluation on the same graph.

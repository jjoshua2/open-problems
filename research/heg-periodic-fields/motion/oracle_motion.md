# Independent point checks of Cross and its refits

Research only. [oracle_motion.py](oracle_motion.py) compares native values with an independent CPU PyTorch implementation on a fixed configuration at each final twist. The check includes a saved local energy, the full score vector, the log-amplitude Laplacian, signed translations, exchange and crystal projection. It tests the evaluator and selected bank rows. It provides no independent sample of the variational energy.

## Replay

Use the HEG research root. The [direct jobs](direct.py) must have finished saving both twists. The native reference requires the day build with the correct simulation cell, density evaluator and polarization-specific kernel. Use NumPy, SciPy and CPU PyTorch.

```bash
source motion/env.sh
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
nice -n 18 python3 motion/oracle_motion.py mxG128r31X010 mxG128r31X011
nice -n 18 python3 motion/oracle_motion.py mxC128r31X010 mxC128r31X011 --bounded
```

Arguments are the two day-format **measurement** keys in order 10 and 11. For another refit replace both keys. The two banks must have the same fit and distinct sampling seeds. The reader expects `day/data/KEY.json`, `day/data/FIT.json` and `work/day/KEY.npz`. Set `--banks DIR` to change the ordinary bank directory. The optional crystal argument `--bounded` additionally reads `work/grid/shiftKEY.npz`. A motion run manifest, when present, must mark the job complete and match its metadata and model digest.

The default report is `motion/data/oracle_KEY10_KEY11.json`. Override with `--out FILE`. It includes source, model and selected-coordinate SHA-256 digests, indices, results, absolute errors, thresholds, timing and peak resident memory. The weight discrepancy divides the absolute difference by $\max(1,|w_{\rm saved}|)$. The trace error is multiplied by $K$ below. A threshold failure gives a nonzero exit after writing the report. Missing inputs or failed structural assertions stop immediately.

## Shared definitions and independent operations

The initial states are [guide31GCross](../day/data/guide31GCross.json) and [guide31CCross](../day/data/guide31CCross.json). This code supports the same polarized parameterization and full per-cell mesh at 64 or 128 electrons and $30\le r_s\le33$. It rejects elastic fields, changed spin sectors and unsupported spin-dependent channels. New spatial transformations require their own independent implementation.

The code extends the CPU [grid oracle](../grid/oracle.py) from X-heg-cap-grid. It reuses that implementation's cell, unrestricted Fourier sums, dipoles, quadrupoles, smooth mixed fields, polynomial backflow, AD trace and two Ewald sums. Native code supplies the comparison values only. The kinetic prefactor in µHa/e is $K=10^6/(2Nr_s^2)$. The parallel-spin cusp slope is $r_s/3$ in scaled Cartesian coordinates. At density parameter $r_s$, multiply the grid oracle's potential, reported at 30 for the same scaled positions, by $30/r_s$. This follows the Coulomb $1/r_s$ scaling. Kinetic terms are evaluated at the target density directly.

The gas determinant fills the entire shifted reciprocal disk before pairing opposite waves into real sine and cosine columns. Only the gas applies the smooth ceiling to the second scalar gate. The crystal uses the original uncapped gate with inner scale 2 at both sizes. Its column sites are computed by integer adjugate arithmetic in the half-open periodic cell. Sorting first by lattice-row parity and then lexicographically fixes the native determinant sign convention.

Let $y_i$ be the backflow coordinate, $R_j$ the site, $L$ the row matrix of the simulation cell, $b=(1,t)$ the twist bits and $p_0$ the Gaussian precision. For integer image $m$, write $d_m=y_i-R_j-mL$. Then

$$
A_{ij}=\sum_m (-1)^{m\cdot b}
e^{-p_0 |d_m|^2/2} u_m^3(10-15u_m+6u_m^2),
\quad u_m=\operatorname{clip}\left(\frac{1-|d_m|^2/r_c^2}{0.36},0,1\right).
$$

The cutoff is 9.4 at 128 and half the simulation-vector length at 64. At most one image is strictly inside the cutoff. The code searches the nine images around the componentwise rounded image and checks uniqueness. The chosen integer is held fixed when differentiating. The cutoff taper and its first two derivatives vanish where support ends. The log determinant and correlations are differentiated with respect to all $2N$ original coordinates, including the backflow chain rule. The sum of the individual Hessian diagonal entries has no stochastic trace error.

## What a case checks

For each twist choose the middle recorded step of chain 3, counting from zero, or the last available chain for a smaller bank. This selection uses no energy information. Compare both signs, logs and gradients under one exchange, single-particle wraps along both simulation vectors, and global shifts by both triangular primitives. The signed state must be unchanged under each primitive shift to permit one-cell momentum integration. The fluid must also preserve continuous translation symmetry. Compare the native pinned kinetic and potential against the independent local values and the pinned bank columns. The Ewald splittings use $\alpha\sqrt{\text{area}}=3.6$ and $4.35$.

For the crystal, replay the Philox shift and anchor from [sample2.project](../day/sample2.py) at the selected flat index, including the RNG calls for the complete bank. The optional second replay uses [bounded.integrate](../grid/bounded.py). These reproduce the saved random inputs. The oracle independently evaluates the signed left, midpoint and right amplitudes $l,m,r$, the two endpoint scores $g_l,g_r$ and both kinetic energies. The signed ratio uses a common log shift for stability.

With $\sigma^2=2/(Np_0)$ and primitive area $A$, let $Z=2\pi\sigma^2/A$ and $g$ be the normalized wrapped Gaussian relative to uniform measure on the primitive cell. The oracle uses nine copies per axis, versus seven in production. The conventional bank stores

$$
w=\frac{lr}{Z(0.97 g + 0.03)(0.04 l^2+0.92 m^2+0.04 r^2)}.
$$

The constant $Z$ cancels in a ratio of sample sums, but matching its convention matters for replay of one row. The separate bounded proposal stores $lr/[0.65 g m^2+0.175(l^2+r^2)]$. Check the mean of the two endpoint energies, the mean kinetic energy $T$ and the row residual $T-K g_l\cdot g_r$. The residual vanishes only in the properly weighted ensemble average. A single projected row cannot test that identity or establish mixing.

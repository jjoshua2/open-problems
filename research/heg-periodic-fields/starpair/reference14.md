# Independent amplitude table for the 14-electron star trial

[reference14.py](reference14.py) uses only NumPy and the Python standard library. The frozen input is [shells/star14_30.npz](../shells/star14_30.npz) in `research/heg-periodic-fields/`. Its [packaging script](../shells/package.py) adds the two-window fit from [qdraw](../shells/data/qdraw.json) to [order/tcs14_30.npz](../order/tcs14_30.npz). The reference implements the same mathematical trial as [shells/state3.py](../shells/state3.py) and [starpair/state14.py](state14.py) separately. Neither evaluator supplies the reference values. An optional comparison calls the selected file's NumPy `make` only after generating the table.

From `research/heg-periodic-fields/` run

~~~bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 18 python3 starpair/reference14.py \
  --params shells/star14_30.npz --configs starpair/reference14.npz \
  --report starpair/data/reference14.json --compare starpair/state14.py
~~~

To compare the older evaluator too, use `--compare shells/state3.py` with a separate report and configuration file. Omit `--compare` to generate the reference in isolation. The table can be passed unchanged to `--configs` in either verifier. For example, with the research-index checkout in `INDEX` and the verifier Python environment active,

~~~bash
JAX_PLATFORMS=cpu JAX_ENABLE_X64=1 CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 \
  nice -n 18 python "$INDEX/verify.py" logpsi-check \
  --instance-file starpair/data/sc_14_P_7_7_30.json \
  --state jax:starpair/state14.py:build --params shells/star14_30.npz \
  --configs starpair/reference14.npz
~~~

## Input, units and normalization

The compressed NPZ round-trips `x` as float64 of shape (60,42), Cartesian xyz in bohr flattened electron by electron, seven up then seven down. `logpsi` has shape (60,) and complex128 values $\log|\Psi|+i\phi$ with $\phi=0$ for positive and $\pi$ for negative real determinants. Both the sign and additive log normalization are fixed. Phase errors use the wrapped difference. `globalSign=-1` indicates a constant opposite convention, while a mixture is reported as null. The check leaves either discrepancy visible and fails on any phase or magnitude error at or above $10^{-6}$.

The simple cubic side in bohr is $30L$ with $L=(4\pi\,14/3)^{1/3}$. Coordinates for density waves, local displacements and stars are divided by 30. The pair polynomials use **bohr** distances and a cutoff $R=30L/2$. For the scalar channel the coefficient inserted at degree one is $(3R^2 a_0-\gamma)/R^3$, giving slopes $\gamma=1/4,1/2$ for like and unlike pairs. A factor $(r-R)^3$ cuts each polynomial off. The displacement multiplies the scaled nearest image by a polynomial also evaluated in bohr.

## Independent checks

* The reference enumerates both signs of every reciprocal vector. It evaluates collective sine currents by explicit pairs and the dressed geminal as a complex weighted orbital product. The zero mode and all six first-shell waves have unit weights before dressing. Higher shells use `node[14:17]`. Conjugate partners make the matrix real. The log determinant includes the fixed subtraction $6\log 2$. No column parity adjustment is applied. Quadratic density powers receive a factor one half because both signs are present. Closed triples are grouped by squared leg lengths, with a distinguished charge leg in charge-spin-spin triples.
* The two radial windows sum all 27 nearest-image shifts by particle label before forming distinct-neighbor products. For a given center and two different neighbors $j,k$, let $S$ be the remaining labels. The one-spectator coefficient is $\sum_{\ell\in S}v_\ell$, while two ordered distinct spectators give $(\sum_{\ell\in S}v_\ell)^2-\sum_{\ell\in S}v_\ell^2$. Contract these directly against scalar, vector and traceless tensor neighbor Gram matrices. The broad scalar and vector terms also supply the older two-moment correction. This checks the compact evaluator's image reduction and its summed moment formulas.
* The default PCG64DXSM seed is 147730. Each of 15 blocks uses the same four uniformly sampled input cells. The report lists the block order. Separate up and down exchanges reverse the sign. Swapping the two spin blocks, independent integer wraps, a common shift through boundaries and cubic inversion with axis reversal preserve it. The wrap block deliberately contains coordinates outside the fundamental cell.
* Four all-electron compression factors and two single-electron factors for both same- and opposite-spin pairs stress the fields. The report gives $\log J$ and $2\Delta\log|\Psi|+\log J$ for each map. The Jacobian exponent is 42 for a global squeeze and 3 for one electron approaching a partner along its minimum image. These deterministic probes check amplitude behavior. The verifier's statistical compression gate needs its own samples from $|\Psi|^2$. Uniform probes cannot test equilibration, kinetic traces, tail reliability or variational energy.

The report records the SHA-256 hashes of the reference code, parameters, compressed configuration table and any compared evaluator. It records component ranges and the paired matrix condition number. No rows are trimmed or selected by determinant size.

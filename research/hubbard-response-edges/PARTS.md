# Thirteen response channels do not improve the cheap correction on held-out groups

26 December 2026 · [Plan](https://github.com/jjoshua2/open-problems/blob/11bc2675ccbc853f7ff7c74bb38bfd61a0a87d40/research/hubbard-response-edges/PARTS_PLAN.md) · [Frozen fit](https://github.com/jjoshua2/open-problems/blob/080a67939fe515c40a5fd7fc2dc41bf74921b56c/research/hubbard-response-edges/parts_coeff.json) · [Training](parts_fit.csv) · [Transfer](parts_test.csv) · [Independent replay](parts_audit.log)

**Keep the old two-coefficient correction.** The 41-coefficient product fit looked better than the pooled ratio on the two training groups. All three held-out point estimates went the other way. The strongest difference was a loss of 7.63 ± 2.83 millionths of t/site. This is a failure to improve reliably. It does not establish that every channel is useless.

## Matched gains

Positive values mean lower energy, in millionths of t/site with one whole-chain jackknife SE. Each group has 40 chains, 3,200 configurations and 800 sampled legal hops. The raw states are the eight-position 6×16 and weighted three-position 6×32 sums. All samples are archived. Groups outside the fit were held out for this particular comparison. Results from earlier studies on those same samples were known.

| Group | Pooled ratio vs raw | Product fit vs raw | **Product vs pooled** | Product vs raw at absolute edge cost |
|---|---:|---:|---:|---:|
| 6×16 first, fit | 4.86 ± 3.29 | 13.52 ± 3.74 | 8.66 ± 2.56 | 9.00 ± 3.66 |
| 6×32 first, fit | 15.13 ± 2.67 | 19.01 ± 3.16 | 3.88 ± 2.86 | 16.27 ± 3.22 |
| 6×16 repeat | 14.18 ± 3.51 | 6.55 ± 3.80 | **−7.63 ± 2.83** | 1.56 ± 3.17 |
| 6×16 newenv | 5.81 ± 3.49 | 3.54 ± 3.40 | **−2.27 ± 3.18** | −1.15 ± 3.58 |
| 6×32 newenv | 12.22 ± 2.94 | 11.59 ± 2.97 | **−0.63 ± 2.04** | 6.80 ± 3.01 |

The plan required three SE over the old pooled ratio on each transfer group and positive central gains over raw when replacing the signed edge cost by its absolute value. No transfer group passed. The absolute edge cost is a diagnostic. The [sparse comparison](SPARSE.md) uses another unbiased edge balance for the same ratio, so the estimates can differ slightly.

**Which part failed?** Even a refit of the original two features alone lost 3.62 ± 1.30, 0.98 ± 1.15 and 3.94 ± 1.05 against the old coefficients in the last three groups. Adding all channels and products to that refit changed gains by −4.00 ± 2.88, −1.29 ± 2.74 and +3.31 ± 1.94. The effect depends on the group. Fitting the 41 coefficients also shrank the leading pooled coefficient from .01884 to .01142. The experiment tests the resulting full fit. It cannot assign the loss to one individual term.

## Construction

Each translated component is a bare amplitude times an intercept and a linear combination of 1,536 terms. [The extractor](parts.cpp) groups those terms at the 13 operator boundaries in the original implementation. For one origin write B for the signed bare sum and W for the 13 contributions, including the bare factors, translation signs and weights. The existing response is A = c₀ B + Σ Wᵢ. No hopping sums appear in the trial. Extracting the individual contributions still costs time.

On the first bridge of each size project Wᵢ onto B with coefficient μᵢ. Divide the residual by σᵢ, its root mean square relative to that of A. Both use the same inverse bridge density and sums over origins. Define

    uᵢ = (Wᵢ − μᵢ B) / (σᵢ A)
    zᵢ = uᵢ / sqrt(1 + uᵢ²)
    r = 2(1 − B/A),  q = r/(1 + r²),  v = r q
    basis = (q, v, z, 2q z, v z)
    trial = A (1 + basis · coefficients)

The continuous amplitude extension is zero at A = 0 because each basis function is bounded. The archive code requires nonzero individual components and projected sums. [Training](parts_fit.py) uses the first two, first fifteen or all 41 features. The objective averages the parent-centered quadratic numerator divided by the parent norm equally across sizes. It splits the edge cost equally between signed and absolute and adds .01 times the squared coefficient norm. The .14 sum-of-absolute-coefficients cap was inactive. The shared product fit used .09269. The old pooled ratio is unchanged. Reported errors condition on the frozen coefficients.

## Reproduction

Start with the [earlier](BRIDGE_REPLAY.md) and [later](ENVELOPE_RESULTS.md) archive parts in a scratch copy. The extra arrays are deterministic functions of those configurations and the frozen checkpoints. These commands regenerate them. No new samples, scorecard or entry changes.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python fetch.py
bash build.sh
bash build_parts.sh
python parts_draw.py bridge16 bridge32
python parts_fit.py fit
python parts_draw.py rep16 newenv16 newenv32
python parts_fit.py test
python parts_audit.py
```

[First](parts_fit_draw.log) and [later](parts_test_draw.log) reconstructions checked 160,000 individual component values including repeats. The largest relative discrepancy in recovering the response was 4.40 × 10⁻⁹ or smaller. The signed sums agreed to better than 2.5 × 10⁻¹² after scaling by 1 + |A| in the [independent replay](parts_audit.py). It recomputes the energy and errors with explicit chain deletions. The maximum absolute discrepancy across 280 checked values was below 6.6 × 10⁻¹⁵.

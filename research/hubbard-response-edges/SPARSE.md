# What happens if we correct only the strongest cancellations?

26 December 2026 · [Plan](https://github.com/jjoshua2/open-problems/blob/071a561f0b668801ac255dab53964c3ed7331649/research/hubbard-response-edges/SPARSE_PLAN.md) · [Screen](sparse_step.py) · [All 195 results](sparse_step.csv) · [Exact small checks](sparse_exact.log)

**Skip this shortcut.** Changing the size of an energy step where stripes cancel helped in the [full calculation](ENVELOPE_RESULTS.md). That suggested spending the work there alone. It saved most calls to the Hamiltonian but lost most of the benefit. The 6×32 result was especially clear. Even allowing the step whenever any two contributions had opposite signs retained only about 7–8% of the full gain by central value.

## Matched comparisons

Use the signed parent A and total magnitude T. Apply the full half-scale step only if |A| < T/3 and otherwise keep A. Compare against the [pooled response ratio](pack_inverse.py) that needs no extra hopping actions. The same five archives were already used for other tests. Newenv identifies the most recent archive on each cell. The data are reused here. Each error is one delete-a-chain SE.

| Group | Gain vs raw | Gain vs ratio | Costly states | Costly legal neighbors |
|---|---:|---:|---:|---:|
| 6×16 first | 40.7 ± 24.6 | 36.1 ± 24.9 | 0.268 ± 0.049% | 3.41 ± 0.73% |
| 6×16 repeat | −17.9 ± 44.1 | −31.9 ± 44.2 | 0.365 ± 0.060% | 4.29 ± 0.73% |
| 6×16 newenv | 98.5 ± 31.8 | 92.7 ± 32.0 | 0.259 ± 0.036% | 2.29 ± 0.45% |
| 6×32 first | −1.6 ± 5.7 | −16.8 ± 5.5 | 0.042 ± 0.008% | 0.92 ± 0.20% |
| 6×32 newenv | −1.3 ± 9.2 | −13.5 ± 9.8 | 0.040 ± 0.007% | 1.06 ± 0.25% |

Gains are reference minus trial in millionths of t/site. The 6×16 raw reference uses eight terms. The 6×32 reference uses three with weights 1, √2, 1. Both latest groups put the neighbor point estimate below 5%. Neither reached three paired SE over the cheap ratio. On 6×16 the two earlier groups constrain how much to read into the latest gain. On the latest groups the largest sampled edge supplied 16% and 21% of the absolute cost respectively.

The primary auxiliary weight was 0.5. With 0.1 and 1 the gains over the ratio on the latest 6×16 were 165 ± 80 and 75 ± 22. On 6×32 they were −10 ± 23 and −15 ± 6. Retaining the cheap ratio on the skipped region gave gains over that ratio of 104 ± 32 and −2 ± 9 at the primary weight. A hard cutoff may introduce large differences across a single hop.

A different change, just relaxing the clipping scale in the cheap ratio, added 0.76 ± 0.82 and 0.09 ± 0.23 over the old ratio on the two latest groups. No resolved gain. The trial uses the same β and γ and requires only the bare and corrected amplitudes.

## Counting effort

At an origin let ψ be the trial amplitude, ρ the bridge density, I the indicator of the costly region and d the number of legal hops from x. Write w = ψ(x)² / ρ(x). The weighted fraction of costly states is Σ w I(x) / Σ w. For legal neighbor evaluations the correct fraction is Σ w d(x) I(y) / Σ w d(x), where y is a uniformly chosen legal neighbor for each sampled source. Both sums use the same source rows and sum over origins. This changes the 6×32 newenv estimate by a factor of about 26 relative to the fraction of costly states. The estimate excludes proposal costs and cache behavior. It cannot predict wall time by itself.

[Direct enumeration](sparse_exact.py) on two rings checked energies and both cost fractions 48 times, including zeros of the projected sum. Maximum discrepancy was below 6.1 × 10⁻¹⁵. Use a scratch copy containing the [three earlier archives](BRIDGE_REPLAY.md) and [two later archives](ENVELOPE_RESULTS.md).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python sparse_exact.py
python sparse_step.py
```

All CSV gains use t/site and a positive value favors the trial. State and neighbor rates in the CSV are fractions. The raw counts of rows with any activated origin are distinct from squared-amplitude-weighted rates. No entry or full verification was changed.

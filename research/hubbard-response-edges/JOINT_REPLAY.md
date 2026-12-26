# Methods and replay for the joint Hubbard tests

[Results](JOINT.md) · [Design frozen before the fresh comparison](JOINT_DESIGN.md) · [One-hop identity](THEORY.md) · [Unfiltered host timing](GROUPED.md)

## Which objects were compared

For x, let vⱼ be the signed amplitude of a stripe translated j sites, including the parity of the permutation returning both spin lists to their sorted orders. Let hⱼ be its Hamiltonian action per site. The code uses vⱼ times the component local energy on nonsingular inputs. Define D(x) = Σⱼ vⱼ(x)². Samples from one stripe can estimate a translation-invariant function of a full orbit. Equivalently, integrate against the uniformly mixed density proportional to D. This requires summing over **all cyclic origins** before taking a ratio.

For coefficients t and cyclic origin j, form Aⱼ = Σᵣ tᵣvⱼ₊ᵣ and Bⱼ = Σᵣ tᵣhⱼ₊ᵣ, modulo eight. At L sites apply

$$
 f_j(x)=1-a\tanh\left[\frac{L}{\tau}\left(\frac{B_j(x)}{A_j(x)}-E_{\rm ref}\right)\right].
$$

Compute the filtered diagonal numerator Σⱼ fⱼ² Aⱼ Bⱼ / D and denominator Σⱼ fⱼ² Aⱼ² / D. The local energy here is the energy of the **sum**. Filtering each component first would give a different state. Use the published per-site centers −0.760047 on 6×16 and −0.758635 on 6×32. The sign of the correction never changes a nonzero amplitude for 0 < a < 1. No trial in the table is a rigorous bound on the true gain.

### Three ways to apportion the same edge

Draw an allowed hop x → y uniformly among dₓ choices. With Hₓᵧ the signed hopping element in total units, add the following per-site contribution for each j to the numerator. Here A = Aⱼ(x), C = Aⱼ(y) and Δ = fⱼ(x) − fⱼ(y).

| Estimator | Contribution |
|---|---|
| Individual, primary | $-H_{xy}\,d_x\,A^2 AC\Delta^2/[L D(x)(A^2+C^2)]$ |
| Mixture | $-H_{xy}\,d_x\,AC\Delta^2/[L(D(x)+D(y))]$ |
| Degree balanced | $-H_{xy}\,AC\Delta^2/[L(D(x)/d_x+D(y)/d_y)]$ |

Multiply by the reciprocal parent inclusion probability for strided sampling. Summing each expression against the two sampling weights D(x)/dₓ and D(y)/dᵧ recovers the same unordered edge term. The last is the conditional mean of either of the first two given the unordered edge. It can reduce the variance of the edge alone. It need not reduce the error of the complete correlated ratio. The fresh 6×32 two-position gains for these three choices were 531(68), 529(68) and 529(68) in millionths.

[Exact enumeration](exact_joint.csv) exercises the three estimators on eight-site periodic rings with 1, 2 and 3 electrons per spin, U = 4, 8, 12 and five shift sums. It uses unequal degrees, explicit sorting signs and a nonzero offset from the parent energy. All 135 energy comparisons agreed with the direct quadratic form to within 9.5 × 10⁻¹⁵ per site. The checks use a deterministic symmetry-breaking wavefunction, with no importance truncation or random edge selection.

[Joint tables](joint.csv) report the additive interaction as E(shift + filter) − E(shift) − E(filtered host) + E(host). Every delete-one-chain replicate recomputes all four ratios. The [additional screens](extra.csv) include the wider step, the three-term analytic window and the degree-balanced estimate. The window matrices use the autocorrelations of v and h divided by D and symmetrized before diagonalization. All previous unfiltered estimates and errors agree to within 10⁻¹². The full sum appears at eight identical cyclic origins, which multiplies all numerator and denominator columns by eight. An initial raw-array check omitted that common factor. The replay compares the same normalizations.

## Replay from saved arrays

Run in this folder in an intact checkout. The first command needs NumPy only. The second uses SciPy and the sibling small-cell code. These commands retain the existing archives.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_joint.py
python3 exact_joint.py
~~~

[Clean replay log](replay-joint.log) · [exact checks](exact_joint.log). For the screens the previous [runs](runs.npz) and [translated parents](translations.npz) supply the original draws. The added archives include both original seeds' previously missing translated neighbors, and all fresh configurations, sampled log magnitudes, signed energies, edge choices and neighbors.

| Archive | SHA-256 |
|---|---|
| [joint-edges.npz](joint-edges.npz) |  a23d20ed650e6f800173b8d0b5ba0d1978f4ff77b7e8102ff1c7726e4ac2d838 |
| [16_933_fresh.npz](16_933_fresh.npz) | 6364f4b9ad2c329e04e81ce3d9b56ab5b4c7033e3d1e4ffd1428579735ff2c67 |
| [32_933_fresh.npz](32_933_fresh.npz) | 4c9b195abde6843c1ceef8e96f33f90e13b7ffa43d6c7dbeb1d88b5d8adc14b0 |

Fresh acceptance rates were .1260 and .1282. Maximum fresh versus sampled log-magnitude differences on the saved draws were below 6.0 × 10⁻¹³. The in-flight rebuild diagnostic also includes ratios at intervening moves. Its maxima were 5.8 × 10⁻¹⁰ and 1.9 × 10⁻⁸. See [16 log](fresh16.log), [32 log](fresh32.log) and [reconstructed neighbors](complete.log). No chain or draw was removed.

For new random paths or regenerated archives use a separate clean copy. NumPy's Linux ILP64 OpenBLAS wheel, OpenMP and a C++17 compiler are required. The [fetch script](fetch.py) validates the exact upstream source and weight hashes. We used Python 3.12.16, NumPy 2.3.5 and g++ 14.2 for the screens. The same mathematical model can follow different Monte Carlo paths on other CPUs and math libraries.

~~~sh
python3 fetch.py
bash build.sh
python3 complete_edges.py
python3 complete_edges.py 16 933 130
python3 complete_edges.py 32 933 130
python3 training_edges.py
bash raw_response.sh
python3 raw_response.py
python3 smooth.py
python3 blur.py
python3 joint.py
python3 joint_candidate.py
~~~

The [deterministic reference](joint_candidate.py) uses every allowed hop to form each corrected amplitude. On one parent plus all its connections the 6×16 four-position version needed 19.13 CPU seconds for 233 rows and the 6×32 pair needed 84.33 for 469 rows. [Timing log](joint-candidate.log). Agreement with the stored parent and sampled neighbor was within 6 × 10⁻¹⁵ in log magnitude with matching signs. These timings illustrate why a nested scorer call is impractical in this implementation. They cannot establish a score. The reference rejects singular component inverses and exact cancellations. It is intended only for nonsingular diagnostics.

### Other controls

* [distill.py](distill.py) fits the missing mean amplitude from the available positions, training on 701 by least squares with a small ridge and a bounded multiplier. The four-term features use powers of the normalized Fourier amplitudes. Overlap deficit means one minus squared normalized overlap against the full eight-term state. [energy_fit.py](energy_fit.py) uses the same nonconstant features with a sign-agnostic quadratic penalty. The extra 701 neighbor views in [training_edges.npz](training_edges.npz) contain only amplitudes. No neighbor energy is needed for those models.
* [curvature.py](curvature.py) uses the ratio of the determinant before and after the scalar response, saved by [raw_response.py](raw_response.py) as ratio16 and ratio32. [scale_test.py](scale_test.py) uses separate particle and hole smoothing times .37 and .43 in place of .40, recomputes the contractions and fits a constant offset on 701. The common-scale reconstruction is checked against both checkpoints. [Smoothing log](smooth.log).
* [blur.py](blur.py) undoes the relative spin sign of neighboring stripes and aligns occupied columns by orthogonal Procrustes before averaging the parameters. For each of −1, 0 and +1 the transformed parameters alone recover the corresponding signed amplitudes. The average and extrapolation with total neighbor weight ±.125 are exploratory. [Gauge checks](blur.log) · [results](blur_test.csv). These and the scale tests can change nodes, so the stored multiplier estimates are diagnostics only. A first energy-fit replay was launched while the training edge archive was being generated and stopped on the missing file. The complete replay uses all its rows.

## Prepare an inexpensive host

The grouped C++ implementation, inputs and packaging operations are unchanged apart from the offsets and weights in the new wrappers. The two new hosts use the original checkpoint files. The builders reject a conflicting output file.

~~~sh
python3 pack_windows.py
python3 check_windows.py
~~~

[Hashes](windows-pack.log) · [connected-energy checks](windows-check.log) · [three-term verifier amplitude check](three32-logpsi.log) · [even-shift check](even16-logpsi.log). In the two hosts 3,654 and 1,868 connected rows on eight parents per cell agreed with signed component energies to within 1.2 × 10⁻¹⁴ per site. Each isolated amplitude check used another 192 rows, maximum log error below 8 × 10⁻¹² and zero phase error. Both wrappers use a separate host per stripe position.

For any actual measurement follow [the current instructions](../../VERIFICATION.md), including checking the current instance, checkpoint and audit first. In a separate experiment folder use the absolute pinned index path and the verifier Python environment. For the three-term example set INSTANCE to the 6×32 JSON and OUT to a new directory. For the two-term baseline use [the existing commands](GROUPED.md). No filtered reference belongs in a submission.

~~~sh
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" \
    --state python:three32/host_state.py:build --params three32/state.npz \
    --configs three32_ref.npz --dir "$OUT"
~~~

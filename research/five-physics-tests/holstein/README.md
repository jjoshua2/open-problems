# A finite-coupling maximum of the energy cost of electron–phonon separability

Half-filled spinless Holstein chain, t = ω = 1, unshifted density coupling, zero-point constant omitted. Energies are per site. Phonon parity permits the positive coupling sign. [Independent review](../holstein-peer/README.md) • [independent contraction](../holstein-peer/independent.py).

D(g) = e_sep(g) − e₀(g). The first energy minimizes over the trace-norm closed convex hull of products between the entire fixed-number electron space and the entire phonon space, allowing spatial inhomogeneity. Use the canonical thermodynamic limit, [prior separation intervals](../../certified-Holstein-TDL-spinless-exact-static-separable-transfer/RESULT.md) and [earlier physical bounds](https://github.com/jjoshua2/open-problems/blob/e79ab95bf56b428bcf84aa237e029fc67bc4adaa/CERTIFIED_THERMODYNAMIC_BOUNDS.md). Only the physical upper at 1.5 changed.

| g | Lower D | Upper D |
|---|---:|---:|
| 0.5 | 0.018217837532 | 0.049324091133 |
| 1.5 | **0.075033661091** | 0.129672954941 |
| 2 | 0.017926825274 | 0.061008897275 |

D(1.5) exceeds D(0.5) by at least **0.025709569958** and D(2) by at least **0.014024763816**. Continuity forces an interior maximum on [0.5, 2]. Both energy densities are finite concave functions of g as limits of infima of affine functions, bounded below by completing the square. D is continuous, vanishes at zero and tends to zero at infinity by the estimate below. Thus a global maximum occurs at finite positive coupling. These three points alone do not locate or establish uniqueness of the global maximum. No implication about entropy, excitation gaps or a phase boundary.

## Uniform large-coupling estimate

On an even chain write H = −K + Σ Bᵢ†Bᵢ − g²N, with Bᵢ = bᵢ + g nᵢ, particle number N, and K the positive-sign sum of Hermitian nearest-neighbor hopping terms with real signs sᵢⱼ. Put Jᵢ = Σⱼ sᵢⱼ(cᵢ†cⱼ − cⱼ†cᵢ), summing over neighbors. A normalized signed neighbor mode and the central mode give ‖Jᵢ‖ ≤ √2. Every bond is counted twice in Σᵢ[Bᵢ,Jᵢ] = 2gK. With x = Σᵢ⟨Bᵢ†Bᵢ⟩/L and a = 1/(√2 g), Cauchy–Schwarz on both commutator terms and Jensen give

    |⟨K⟩|/L ≤ a(√x + √(1+x)).

Extend from the oscillator core by form continuity. Localized electrons and displaced vacua attain −g²N/L in the separable class. Use √(1+x) ≤ 1+x/2 and maximize a + a√x − (1−a/2)x. This proves D ≤ a + a²/(4−2a) when a < 2 uniformly in L. At small g a Fermi sea with uniform displacement −g/2 gives e_sep ≤ e_free −g²/4 while completing the square gives e₀ ≥ e_free − g²/2. Thus D ≤ g²/4.

## Exact variational improvement at g = 3/2

For even L take open blocks with sites starting at zero. Transform labels to sᵢ = nᵢ on even sites and 1−nᵢ on odd sites, with aᵢ = (−1)ⁱ(bᵢ+g/2). Use unnormalized phonon vectors (aᵢ†)ʲ|0⟩ in this displaced chart with squared norms j!. In ordered electronic occupation basis, adjacent hopping has matrix element −1 between 00 and 11 in the s labels. In the half-filled sector the on-site sum becomes

    Σᵢ [aᵢ†aᵢ + g(sᵢ − 1/2)(aᵢ + aᵢ†) − g²/4].

The discarded term is proportional to Σᵢ(nᵢ−1/2), exactly zero. The trial amplitude is the product of the integer matrices A[s,j] in [trial6.json](trial6.json) between boundary index 1 on each end, zero-based. Each nonzero entry satisfies q_left + q_right = s and the boundary charges vanish. Alternating summation telescopes, hence exactly L/2 electrons. The phonon truncation selects a trial vector. Its Rayleigh energy uses the full oscillator Hamiltonian.

Define E = Σ j! A[s,j] ⊗ A[s,j]. F inserts 16 times the displayed local energy. Its diagonal weight is (16j−9)j! and each neighboring j,j−1 direction has weight (24s−12)j!. Set B = Σ j! A[0,j] ⊗ A[1,j]. The two-site insertion is −16[B²+(Bᵀ)²] because the frozen matrices are symmetric. Starting with v₀ the paired boundary vector, w₀ = v₋₁ = 0, iterate

    vₗ = E vₗ₋₁
    wₗ = E wₗ₋₁ + F vₗ₋₁ − 16[B²+(Bᵀ)²] vₗ₋₂.

Divide the boundary component of w by 16L times that of v. Only integer arithmetic enters this enclosure. At L = 1,024 the trial lies in [−1.411065486088, −1.411065486087]. Fixed-number blocks give zero expectation for all interblock hopping. A bounded remainder, or subextensive filling adjustment, can use fixed occupations and displaced vacua. This already establishes the ordering.

### Long blocks

For L = 32,768 the [independent sequential enclosure](../holstein-peer/TRIAL.md) and [binary powering](power.py) both give **[−1.411360706152, −1.411360706151]** for the trial. For the latter, stack (vₗ, wₗ, b vₗ₋₁), multiply its one-step map by b = 2^55 and square 15 times. The scale is common to all entries. At each stage enclose the square of M ± R by M² ± (|M|R + R|M| + R²), where the midpoint matrix is rounded down and R covers both endpoints. Remove a common power of two with outward rounding. These are integer operations. Since the numerator is negative and the norm is positive, the upper endpoints of both yield an upper energy bound. See [log](power.log).

The improved thermodynamic upper **−1.411360706151** lowers the old one by **0.021317614151** and leaves width 0.054639293849 above the lower −1.466. It remains above the listed extrapolation −1.41606. No official measurement.

### Independent extension to an interval

The [second derivation](../holstein-peer/PEAK.md) uses positive electronic paths on an open chain to prove concavity in squared coupling, scalar separable trials and a two-site operator bound. It places **all global maximizers in (0.69, 1.94)** for g ≥ 0. The new [forward check](forward.py) independently certifies the exclusions using leading principal minors instead of backward pivots. The final surrogate tail node has diagonal 15−g²/4+δ, as in the audit. On [2.8,4] use a 0.001 grid, then use the localized trial. On squared couplings [3.762,7.84] use intervals of length 0.002 with the fixed midpoint field, cosine moments through degree eight and a geometric bound from degree nine. The resulting worst upper there is less than 0.075025. The smaller-coupling check reuses the elementary π inequality of the audit. Together the two rational checks give D ≤ 0.075030 outside the bracket. This extension was reviewed internally. Neither a formal proof assistant nor an outside referee has reviewed the full argument.

The [proposed asymptotic expansion](../holstein-peer/ASYMPTOTICS.md) is a separate research lead awaiting another analytic review. None of these statements require that expansion.

## Reproduce

Python 3.12 and NumPy are sufficient for verification. SciPy is used only for refitting.

    python exact.py trial4.json
    python exact.py trial6.json
    python power.py
    python forward.py
    python ../holstein-peer/independent.py
    python ../holstein-peer/check.py

See [D=4](exact4.log) and [D=6](exact6.log) for all doubling lengths. The first passes the target starting at 256. The second misses through 16 and passes starting at 32. The independent contraction tests the second tensor using a different on-site operator, one directed hop and an explicit two-site replay. Optional proposal commands in a scratch copy follow.

    OPENBLAS_NUM_THREADS=1 python fit.py -1,0,0,1 7
    OPENBLAS_NUM_THREADS=1 python fit.py -1,0,0,1,1,2 8

The frozen tensor hashes in the exact logs determine the proof. Floating-point optimizers can differ between platforms.

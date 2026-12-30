# Normalized cubic Lanczos on two trained magnets

[Reservation](https://github.com/jjoshua2/open-problems/blob/1810a69832feeae6644618adbb35c59b65e05324/claims/X-trained-cubic-magnets.md) · [Small-system controls](../krylov-normalized-cubics) · [Fit and held-out tests](https://github.com/jjoshua2/open-problems/actions/runs/52648389027) · [Full exchange replay](https://github.com/jjoshua2/open-problems/actions/runs/52648941580) · [Independent amplitude checks](https://github.com/jjoshua2/open-problems/actions/runs/52649772575) · [Research pairs](https://github.com/jjoshua2/open-problems/actions/runs/52650192265)

**Three-step Lanczos (K3) led on both cells at matched CPU cost.** Both cubic versions lowered the held-out estimates relative to the previous bond correction. Adding diagonal features to the cubic basis helped much more on pyrochlore. All estimates below are screens. K3 in particular had large outlier effects, so its nominal errors can be optimistic.

## Matched comparison

Both periodic Heisenberg cells have 192 unit bonds, spin 1/2, and equal up and down populations. The energy convention is S·S per site. The [trained pair hosts and previous bond correction](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large) are fixed. The two-step polynomial is K2. The prior column compares with the same host and its retained bond response on matched samples. The arms share draws but may stop at different prefix lengths. The differences compare changes within each arm first. Negative is better.

| Sites | Fit | Rank | Rows for fit / test A / B | CPU s | Energy per site | Δ K2 ×10⁶ | Δ prior ×10⁶ | Tail exponent A / B | Largest share % A / B |
|---|---|---:|---|---:|---:|---:|---:|---|---|
| 64 | Basic | 14 | 11136 / 11232 / 11232 | 192.98 | -0.4982471 ± 0.0000604 | -383.0 ± 17.8 | -77.8 ± 28.4 | 2.37 / 2.11 | 2.6 / 2.6 |
| 64 | Combined | 21 | 11040 / 11232 / 11136 | 192.71 | -0.4984221 ± 0.0000729 | -557.2 ± 38.4 | -254.9 ± 45.3 | 2.21 / 1.96 | 5.2 / 12.9 |
| 64 | Three-step | 4 | 10368 / 10464 / 10368 | 192.21 | -0.4991348 ± 0.0002757 | -1284.1 ± 262.1 | -981.6 ± 255.6 | 1.37 / 1.35 | 40.6 / 31.8 |
| 96 | Basic | 14 | 7872 / 7872 / 7872 | 192.71 | -0.4402158 ± 0.0000327 | -54.7 ± 5.8 | -32.2 ± 9.7 | 2.48 / 2.48 | 5.0 / 4.7 |
| 96 | Combined | 21 | 7872 / 7968 / 7872 | 193.27 | -0.4402381 ± 0.0000366 | -76.2 ± 13.4 | -53.8 ± 15.1 | 2.06 / 2.49 | 14.2 / 3.5 |
| 96 | Three-step | 4 | 5952 / 5952 / 5952 | 192.49 | -0.4404972 ± 0.0001036 | -343.8 ± 87.6 | -312.4 ± 88.5 | 1.57 / 1.39 | 19.2 / 50.9 |

Each arm got 64 CPU seconds per stage, finishing the current batch of 96 rows. Times above include the small linear solve and statistics. Shared drawing cost was 24.2 s on 64 and 84.2 s on 96, paid once for the three stages of each cell. Adding the same drawing charge to each method leaves the ordering unchanged. Compilation, common calibration, diagnostics, replay and full verification are separate. The fit used the original implementation throughout. The later faster evaluator did not change this comparison.

- Combined minus basic was −174.2 ± 26.6 and −21.5 ± 13.0 in millionths per site, in order of increasing size.
- Combined minus K3 was +726.9 ± 259.5 and +267.6 ± 85.2 in the same units. K3 used only two sampled edges for the outer energy application, versus eight for the two cubic fits. The fitted amplitudes themselves are evaluated with all edges.
- The Hill exponent uses the largest floor(√rows) absolute contributions to the centered energy numerator. The largest share is the largest squared contribution divided by the sum of squares. Neither is a verifier verdict. One K3 sample contributed 50.9% on shuriken. K3 also had the lowest energy and smallest residual variance on all four 192-row replays with the complete Hamiltonian. These reuse held-out rows. On shuriken the combined fit lost to K2 on the first short replay (+77) and won on the second (−180).
- The unadjusted inner-product estimates for Δ K2 were −466 ± 73, −631 ± 95, −1539 ± 478 on pyrochlore and −41 ± 44, −48 ± 52, −359 ± 131 on shuriken, in table order. These share training-fitted edge controls. The reported primary estimator additionally moves the parent cross term onto the fully evaluated parent by Hermiticity.

## Method and checks

The signed projected pair determinant is the common host. Use the ratios of its first two centered Hamiltonian images to the host. Whiten these against the host on a separate pilot and multiply both by 1/4. At each configuration, call the resulting values a and b. Append the seven quadratic and cubic monomials in a,b divided by 1+a²+b², then a²/(1+a²), a³/(1+a²) and their two Hamiltonian images. The basic span has 14 columns. The combined version adds 11 columns from the diagonal energy scaled by 1/48. Three powers multiply each K2 coordinate and the first two powers also get one Hamiltonian image. K3 adds a single full third image to K2. Each method uses the same overlap cutoff on residual coordinates and the same 0.20 total-energy penalty away from K2. See [compare.py](compare.py) and [spin.cpp](spin.cpp).

Each stage uses 24 fresh balanced chains. Start with 160 determinant sweeps, then 96 bridge sweeps, saving every second sweep. The positive bridge multiplies the determinant probability by F² + 0.02(1+R) + 0.002 V², where F is the signed K2 factor, R the sum of squared off-diagonal contributions and V the centered quadratic ratio. Direct exchanges are mixed in at 5%. The pilot has 128 rows per chain with seed 711000+N. Fit and two test seeds start at 810000+100N. Use stratified sampling proportional to 0.2 plus the absolute determinant ratio to estimate the extra Hamiltonian images. Freeze all coefficients and the linear control before opening either test. Errors combine the two independent delete-one-chain jackknives in quadrature with equal weights. No clipping or seed replacement.

[Pyrochlore data](result64.json) and [shuriken data](result96.json) include pilot constants, weights, seeds, timings, per-chain totals and omissions. The [64](audit64.json) and [96](audit96.json) audits include the replay results. The independent NumPy code [reference.py](reference.py) reconstructs the determinant minors and all neighboring contributions at the 48 archived centers per cell. Worst relative amplitude error across all arms was 7.63×10⁻⁸.

### A faster evaluator for the two cubic fits

The expensive terms transport the non-linear functions from a neighbor reached by one exchange. The matrix products Y and Y2 already used for the second moment can also give that neighbor's local energy. For an active pair i,j with determinant block M and determinant P, the exchange correction adds the diagonal shift plus (D/2 + (P Y2)ⱼᵢ − tr(adj(Mⱼᵢ) (M Y)ⱼᵢ))/Pⱼᵢ to the center energy. D includes the return bond and the bonds that become active after exchanging spins. Near small pivots or extreme energies the evaluator reverts to the original path. The [implementation](prepare.py) checks the source hashes before applying this identity.

[Direct checks](https://github.com/jjoshua2/open-problems/actions/runs/52649876370) on all 11,456 archived rows plus 4,096 random balanced rows gave a worst relative change of 5.20×10⁻⁹. CPU per combined amplitude changed from 435 to 305 μs on 64 and 921 to 663 μs on 96 on that runner. These are host timings. They exclude sampling and verifier overhead.

## Total spin

The [spin-raising test](https://github.com/jjoshua2/open-problems/actions/runs/52650855330) uses one adjacent magnetization-one configuration per archived center. For a singlet all amplitudes that reach that configuration under the total raising operator must sum to zero. Divide the absolute signed sum by the sum of absolute values. The residuals were as follows.

| Fit | Median on 64 | Max on 64 | Median on 96 | Max on 96 |
|---|---:|---:|---:|---:|
| K2 | 4.3e−15 | 2.5e−13 | 1.9e−14 | 7.6e−11 |
| Basic | 0.00397 | 0.0521 | 0.00249 | 0.1730 |
| Combined | 0.00435 | 0.0811 | 0.00379 | 0.1741 |
| K3 | 9.6e−15 | 2.9e−13 | 2.1e−13 | 6.8e−11 |

**Both cubic states break total-spin symmetry** on both cells. Every cubic witness exceeded 1e−7. No polynomial witness did. This is a pointwise test, so the percentages cannot be interpreted as the weight outside the singlet sector. The [scorer](https://github.com/jjoshua2/verifier/blob/248067cfa4da20afa2d92c50c1670c1254aa2b9b/qrec_verify/hamiltonians.py) fixes total Sz to zero. All four states keep that constraint. A useful follow-up would penalize the sum of squared raising amplitudes in the small fit and test leakage on new witnesses and energy on new chains. An exact projection would require a separate check.

## Reproduction

Use this directory as the working directory. The three [raw binary checkpoints](checkpoints) are frozen and their SHA-256 digests are in [SHA256SUMS](SHA256SUMS). Use Python 3 and g++ with OpenMP on little-endian x86-64 Linux. The offline C host only needs the Python standard library. Its build uses the four files under original from [the archived solver](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust). The same source hashes are checked in both modes. Building writes generated files into the working directory.

```bash
sha256sum -c SHA256SUMS
bash build-host.sh
# Load c:fast.so with the corresponding checkpoints/host-N-arm.dat
# Recompute paired effects from the fixed screen totals with NumPy
python3 summary.py
```

[Rebuild and byte checks](https://github.com/jjoshua2/open-problems/actions/runs/52650627686) compare all three checkpoint files with independently regenerated packed files and compare the offline shared object with the original build. To regenerate the guides, reference tests and six fits from the saved coefficients, start from a clean checkout whose origin is jjoshua2/open-problems. Set V to an absolute checkout of [research verifier 2.10.0](https://github.com/jjoshua2/verifier/tree/248067cfa4da20afa2d92c50c1670c1254aa2b9b), install its pinned requirements under Python 3.13, and run the following once per cell.

```bash
export SITES=64  # or 96
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bash build.sh
bash check.sh "$V"
python3 spincheck.py "$SITES"
python3 audit.py "$SITES" > replay.log
```

Only run `python3 compare.py "$SITES"` in a separate scratch checkout to do a new fit. It replaces resultN.json locally. CPU-dependent stopping means a refit will usually differ. The [original screen workflow](https://github.com/jjoshua2/open-problems/blob/0c96cb97ea00d16012a5877f91448dedca1a033f/.github/workflows/trained-cubic-magnets.yml) records the environment.

The three full **research** measurements use [this immutable runtime plan](https://github.com/jjoshua2/open-problems/blob/9f37dcd5a5a8dfbdcf2bc97f9dd37f34dc83cd80/research/trained-cubic-magnets/run-20261230.json) and [these commands](pair.sh). Check the [live research log](https://github.com/jjoshua2/open-problems/blob/research-index/log/2026-12-30-X-trained-cubic-magnets-Codex.md) before starting any job. Do not repeat a finished pair. The scorecards and pair verdict determine eligibility.

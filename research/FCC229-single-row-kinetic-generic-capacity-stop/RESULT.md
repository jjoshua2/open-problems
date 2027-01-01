# FCC229 single-row independent kinetic diagnostic: generic capacity nonadmission

Prospective generic-only reservation 9f531e9f3b461b6e4ee55795694b11403f8c8885, exact reviewed design and independent native and finite-difference sources. This was a prerequisite for separately reserving one specific uploaded configuration, not a full local energy, Monte Carlo sample pair, or QMBL record. **The capacity gate failed. No uploaded ZIP or target configuration was accessed in this run.**

## Actual generic runs

- Native: exact pinned capped3d.cpp compiled under the fixed flags and installed ILP64 OpenBLAS, exit 0, 10.354s, child HWM 239566848 bytes. The compiler emitted a static `memset` range warning at line 210; preserve rather than waive unrelated source issue. Exact dynamic symbol and dependency checks exit 0. Native N7 free and correlated fixed controls exit 0, 0.898s, HWM 32845824 bytes. Native analytic K total 0.016476386700453507 Ha (free) and 0.016565356108293728 Ha (correlated), only unrelated generic fixtures.
- Independent FD: separate fresh process, exit 1 after 14.980s (HWM 46161920 B), with terminal reason `ValueError: capacity forecast`. All 12 literal rejection controls, three fixture centers, 84 direction rows (21 coordinates at two steps for each of two N7 cases), four sums, free exact eigenvalue check and all 64 full-shape unrelated N229 amplitude/SVD/geometry/receipt calls completed. No FD terminal PASS was emitted. No comparator process ran, because the two-branch prerequisite was not met. Do not infer crosscomparison success from the prefix.
- Actual 64 full-call seconds: min .106333982, median .153354176, mean .1998449179375, max .749706112. Strict predetermined forecast 1.5×max64×2749+120 = 3211.413152832 s (~53.52 min) >720 s admission threshold for the separately prospective 900 s actual run. Mean-only extrapolation (~9.16 min) cannot substitute for the predeclared conservative forecast. No adaptive retiming, cap/fixture/parameter change, or target release.
- One CPU6, total 27.187s inclusive; native/FD independent fresh exec. AS hard 1 GiB and child HWM below 512 MiB. External sampled process count one (may miss compiler descendants), so do not interpret sampled RSS as exhaustive process-tree measurement. All final manifests verified. No raw ZIP, production state, Ewald, Hamiltonian potential, full local energy or sampling adjudication. Existing Q15/Q25 production owner scope remains unchanged.

## Reproducible receipts

Archive includes exact generic-only implementation/independent reviews, locked design, toolchain/source hashes, retained actual output/error streams, manifests and root authorization; no uploaded raw archive/config or user wavefunction parameters. Concatenate `evidence.tar.gz.part00` through `part03` in order, SHA256 combined 2244657b59d78df718c061234044ce64ffb61da4dd209882006cc4e40f124bd5, 228896 bytes. Per-part SHA256:

- 00 ee46e52f0518a466716aedf4a61578d6a2f07bcb8ec184f7ef5321f6271217fa
- 01 4d72a031eed90b45cbfd2a73118773d3cecfe1bbc8f0a33e8a775d64fa135791
- 02 82cc7065373fec44dad5cd97e7d571a5ea9526aae0df80d52cb51d6bd0abb6a1
- 03 4ddb13f2dd72421b14d443a3205dab093ecc26fd1003338dc043c8d5b0d69fb4

Extract, then `(cd native && sha256sum -c FINAL.sha256)`, `(cd fd && sha256sum -c FINAL.sha256)`. The original generic-only run exited without target authorization. The exact output prefix and compile warning persist.

# Mg scalar BFD held-out fixed ccECP donor: material excited-sector upper gain, primary NONWIN

Actual neutral Mg scalar BFD, Z12/core10, two active electrons, literal BFD semilocal ECP (not ccECP or Stuttgart, no CPP/SOC). The fixed, unchanged six-direction donor q and seven radial profiles from the ccECP calculation were evaluated without fitting or a new Ritz. Independently verified continuum Rayleigh interval **[−.715929612405,−.715926930733] Ha** for the odd ^3P trial. The strongest prior BFD triplet upper −.707909979001 improves by **.008016951732 Ha**, and gain versus recomputed identical old BFD parent lower is ≥.00801399994788 Ha. Old matched same-state interval [−.707912930786,−.707910023150] Ha, old parent basis index1 s0×p1, not ccECP index0. No exact excited eigenvalue equality.

**Predeclared primary U≤−.717000: NONWIN. Original rank complement−.716436: NONWIN. Stretch/first overall: NONWIN. Secondary material upper improvement: PASS.** Both independent full-domain exact q calculations agree. All13 G equal,13 H/43 R entries overlap, each6200 cells,806 H chunk overlaps,5332 R chunks in both prefix/reverse methods (different disjoint assignment but normalized sum overlap), all36 Gram and6 positive pivots exact,36 H entries overlap and signed ratio/norm exact. BFD-specific old-parent and archived J/K compatibility, exact radial hash and unchanged donor. See [full independent comparison](FINAL-REPORT.md), [CROSSCOMPARE.json](CROSSCOMPARE.json). A pretarget source wiring defect was independently detected, fixed by strictly equivalent helper lift, and separately re-reviewed under the same absolute hard cap before the one actual target run; original and corrected manifests and no rerun are preserved.

## Separate retrospective physical implication (not a revised primary gate)

A distinct independently sourced prior radial count already proves an improved rank-three complement floor **−.708466 Ha**, as shown in [posthoc proof and source audit](posthoc-complement/INDEPENDENT-RETROSPECTIVE.md). No new solver. The new U is below that floor by .007460930733 Ha, while the prior archived U is above it; all other triplet sectors excluded. This proves the actual **lowest triplet is a single odd ^3P multiplet, nine full spin-angular states (three fixed M_s=0)** and later distinct triplet separation ≥.007460930733 Ha.

This is an explicitly posthoc retrospective implication of the independently verified new upper and an older full-domain radial count, not a successful fixed primary gate. The first overall excitation spin remains unresolved because the odd singlet lower −.750000 is below the new triplet upper. No first-level dipole-darkness, new ground energy, official record or experimental claim.

## Complete lossless archive

    mkdir -p restore/Mg_BFD_fixed_ccECP_triplet_transfer_author
    cat author/evidence.part-* > restore/author.tar.zst
    cat peer/evidence.part-* > restore/peer.tar.zst
    sha256sum restore/author.tar.zst restore/peer.tar.zst
    tar --zstd -xf restore/author.tar.zst -C restore/Mg_BFD_fixed_ccECP_triplet_transfer_author
    tar --zstd -xf restore/peer.tar.zst -C restore
    (cd restore/Mg_BFD_fixed_ccECP_triplet_transfer_author && sha256sum -c PRELOCK.sha256 && sha256sum -c FINAL.sha256)
    (cd restore/Mg_BFD_fixed_ccECP_triplet_transfer_peer_fresh && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c FINAL-INDEPENDENT.sha256)
    (cd restore/Mg_BFD_fixed_ccECP_triplet_transfer_peer_compare && sha256sum -c FINAL.sha256 && python3 -B compare.py && sha256sum -c FINAL.sha256)
    (cd posthoc-complement && sha256sum -c FINAL.sha256 && sha256sum -c POSTHOC-FINAL.sha256 && python3 -B exact.py | cmp EXACT.json -)

Author archive SHA 9d34eaa7a9244a60c2265bfb875d437ae9c31df8d6771e28a57a09c86183d126; peer plus comparison SHA f9b53bfa4041da80ec1dfe6957c3bd2fa1d14abae486eb3252b10f064033b188. Full ordered reassembly, exact manifests and crosscompare replay verified. Posthoc addendum is independently reviewed, separate from the frozen source pointer and primary transfer.

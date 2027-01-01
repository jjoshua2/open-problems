# Exact weakest-confinement N3 quantum dot: first quartet and stronger bounded Coulomb method

For the actual three-electron full planar Coulomb harmonic trap at literal ω=0.444445 (88889/200000, no magnetic field), the inherited ground is S=1/2, L=±1, COM-ground, with four full spin-angular states. The first distinct excitation is now **exclusively S=3/2, L=0, COM-ground, reflection odd, one spatial copy and four full spin states**. The first gap is rigorously in **[.107026071408189,.240384663041386] H***. This is source-specific finite continuum spectroscopy, not eigenenergy equality or a new ground-state score.

The archived 74D pseudoscalar finite trial was redivided exactly in both lanes, Rayleigh outward [3.359895401041385,3.359895401041386]. Although the finite trial is not assumed pure spin, the true whole S=1/2 reflection-odd L0 sector has no K≤2 (the K2 area is fully alternating spatial, pure quartet); prior full K≥3 isotropic radial floor3.582807502320342 bounds that competitor. Thus its low Rayleigh quotient proves a quartet upper 3.359895401041386, stronger than prior pure area trial3.475539920636592. The same-source quartet spatial uniqueness and other angular/COM exclusions were independently authenticated.

New fixed mean-square Jensen Gaussian bound uses α=average s² on each positive Schwinger interval instead of the prior right endpoint: convex e^(−s² r²) gives pointwise stronger lower with full omitted positive tail. Complete relative oscillator P2/4/6/8 and full infinite Q≥10, exact product of all ordered terms, β Jensen tangent at R²16 with δ3/16. Both whole even competitors L0 reflection-even and |L|2 pass strict full-domain Schur lower at fixed ℓ3.360895401041386, .001 above the new quartet upper. Thus every competing sector is above the quartet; no extrapolation of other ω bounds.

Independent circular/Cartesian bases dimension13/24, all 264 raw and 69696 ordered products, signed group counts264/33015, folded176/18182 with full weights768/589824, exact basis maps/inverses and Gram/H0, 91/300 product polynomials, all 2240 moment intervals, full M/M2/B and both primary/free Schur interval congruences with directed-pole correction, every positive native pivot. Strict reserve and both separate fixed gates pass. Both actual snapshots frozen before numerical exchange. [Full independent report](FINAL-REPORT.md), [CROSS.json](CROSS.json). No oscillator truncation used as lower, no fit/threshold scan or new ground/theory of physical magnetic response.

## Complete archive and reproducibility

    mkdir -p restore
    for k in author peer cross; do
      cat transport/$k.part-* > restore/$k.tar.zst
      tar --zstd -xf restore/$k.tar.zst -C restore
    done
    sha256sum restore/*.tar.zst
    (cd restore/qdot_N3_w0444445_mean_square_author_prelock && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256)
    (cd restore/qdot_N3_w0444445_mean_square_peer_fresh && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c FINAL-INDEPENDENT.sha256)
    (cd restore/qdot_N3_w0444445_mean_square_cross_compare && sha256sum -c FINAL.sha256 && python3 -B compare.py && sha256sum -c FINAL.sha256)

Author archive SHA44e7ca39e8cedf6c6ac015dab2b17e8c905c9fccdd40cbfc05d749731b257a16, peer aff7f221500ba63cfe55ded033c0dd4c3d36d06cb9f3c0af316177ae44324596, cross2e346d95751610e0af380a8e48f2518c37b4f1b1df31fd6a13f1970a230575aa. See [transport manifest](transport/TRANSPORT.sha256) for every exact full archive/part hash. Full restore and replay PASS with cross JSON equal. Peer guarded writer pretarget repair and both original/corrected manifests included; no target rerun. No official score.

# Exact full-continuum QDot2D N3 ω4: first distinct excitation is a spin quartet

For the literal full planar harmonic trap with three electrons, ω=4 and 1/r Coulomb, the ground remains an S=1/2, L=±1, COM-ground doublet of orbital partners. The first distinct excited level is **the unique spatial S=3/2, L=0, COM-ground, reflection-odd quartet, four full-spin components**, with gap [2.478210387018514,3.131780011946501] in total effective hartree (inherited quartet bracket now identifies the actual first distinct level).

The predeclared threshold 23.760942411946501 exceeds the prior physical quartet upper 23.759942411946501 by .001. Complete competing even sectors (L0 reflection-even dimension3 and |L|2 real cos dimension5, sin equivalent) pass strict full-domain bounded-Coulomb Schur on the complete relative oscillator shells 2/4 and entire exterior ≥6. The remaining reflection-odd S1/2, odd-L, high-L and COM states are excluded by prior exact arguments. No ground/first energy endpoint newly tightened; the new result is the spin/orbital identity.

Author circular and independent Cartesian exact bases agree through rational invertible congruences, det1024 and262144. All raw264 primitives, grouped176/18188 product weights, 176 moment intervals, M/M2/B and both Schur matrices (170 cells) overlap, all strict positive pivots, primary and matched free. The peer used independent directed moments and separately froze before comparison. Relative tail analytically full, no oscillator truncation promoted to lower. Full [independent crosscomparison](INDEPENDENT.md) and [exact output](CROSS.json).

Reproduce full post-freeze comparison by extracting both archives into a new directory (GNU tar with zstd):

    tar --zstd -xf author.tar.zst
    tar --zstd -xf peer-plus-cross.tar.zst
    (cd qdot_N3_w4_first_quartet_author_prelock_20270101 && sha256sum -c PRELOCK.sha256 && sha256sum -c FINAL.sha256)
    (cd qdot_N3_w4_quartet_peer_run && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c FINAL-INDEPENDENT.sha256)
    (cd qdot_N3_w4_quartet_cross_compare && sha256sum -c FINAL-COMPARISON.sha256 && python3 -B compare.py && sha256sum -c FINAL-COMPARISON.sha256)

Author archive SHA256 3a74189f3fd4166924516d34a4982e979efbe1b4c7a4bdda370891266d5a12c4, peer+cross bf5fbca059c4f5ca3c22bb441d24ac26ac3546b8148e4e8f3855a3aa15c6145b. Both restored bit-exact and compare.py replay verified identical CROSS.json. Author RESULT.json is two lines, first generic control log and second complete JSON; empty auxiliary summary is preserved (initial parser expected single JSON). No rerun was performed. Exact independent source/pin, controls, resource limits and preregistration included. No official score or bulk phase implication.

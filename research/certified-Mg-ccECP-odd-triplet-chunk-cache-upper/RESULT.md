# Exact Mg scalar ccECP: first excited level is a ninefold, charge-dipole-dark triplet

Literal neutral Mg, Z=12/core10, two active electrons, scalar semilocal ccECP only, no SOC or CPP. The predeclared six-direction normalized antisymmetric odd-triplet sp/pd trial has independently certified full continuum Rayleigh interval **[−0.724540891317,−0.724538155094] Ha**. This is an upper witness, not an eigenenergy interval. Previous archived upper −0.703856130097; the identical old physical sp state with tighter exact direct integral has interval [−0.711538594966,−0.711536540210] Ha (gain≥.007680410113), enough for the primary multiplicity gate alone but not first overall spin. New fixed six-direction mixing gains ≥.012999560128 Ha beyond the old state's exact lower expectation; absolute new upper improves the archived endpoint by .020682024997 Ha.

Using the independent prior odd P triplet rank-three complement floor −.710947, the prior unique even scalar singlet ground, odd P singlet floor −.719354, other L0 even floor −.703000, L≥2 −.700613, L1 even −.636672, empty odd L0 and essential floor −.544788, the first distinct full energy is exclusively **odd L=1 S=1, ninefold full spin-angular multiplet** (three fixed M_s=0). Any later distinct energy is separated from the first by ≥.005184155094 Ha; later triplet by ≥.013591155094 Ha. Since spin-independent electric charge dipole preserves S, the first triplet cannot be excited from the singlet ground by this operator. Any charge-dipole spectral support lies ≥.005184155094 Ha above the first (not a claim any specific higher line is bright). See [matched-source selection-rule proof](spin-selection/SPIN-SELECTION.md). No experimental or all-electron/SOC, bulk phase, new ground energy or leaderboard score claim.

The original resource-only stop had no physical candidate. Exact memory-bounded prefix chunk method (old rows reused) admitted a fresh complete run at 1.022568314s generic, 43.03% faster than prior 1.794884s; forecast658.133s <850s. Author physical execution 119.300s and total269.373s, RSS71820KiB. The independent alternate reverse-suffix and direct same-cell primitive, exact angular monomial implementation passed its own generic admission, and target108.850s. Same seven-profile radial hash and fixed q; 43 R, 13 G, 13 H rows over 6200 cells, all 36 matrix elements, 6 positive Gram pivots and 806 H chunk intervals compared. Both R chunk assignments complete (prefix/suffix differ, not same hash), all row intervals overlap. Independent exact fixed-q norm and signed Rayleigh agree at outward12 digits. Old archived components replayed. Both snapshots frozen before numerical exchange, one fixed proposal only. See [independent full report](FINAL-REPORT.md) and [crosscomparison](CROSSCOMPARE.json).

## Complete lossless restore and comparison

Create a new restore folder, reassemble and verify both exact packet archives, and extract into the indicated sibling directories:

    mkdir -p restore/Mg_ccECP_odd_triplet_chunk_cache_author restore/Mg_ccECP_chunk_cache_blind_peer_20270101
    cat author/evidence.part-* > restore/author.tar.zst
    cat peer/evidence.part-* > restore/peer.tar.zst
    sha256sum restore/author.tar.zst restore/peer.tar.zst
    tar --zstd -xf restore/author.tar.zst -C restore/Mg_ccECP_odd_triplet_chunk_cache_author
    tar --zstd -xf restore/peer.tar.zst -C restore/Mg_ccECP_chunk_cache_blind_peer_20270101
    (cd restore/Mg_ccECP_odd_triplet_chunk_cache_author && sha256sum -c PRELOCK.sha256 && sha256sum -c FINAL.sha256)
    (cd restore/Mg_ccECP_chunk_cache_blind_peer_20270101 && sha256sum -c PRELOCK.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c FINAL.sha256 && python3 -B compare.py && sha256sum -c FINAL.sha256)
    (cd spin-selection && sha256sum -c FINAL.sha256)

Author archive 06bd7600d3f9ba2def343429e8993cc3bde20f91490c3756509feaba700db1d7, peer archive adad56a33c14c4979b1d50dd066302fd88d6536ed27d24996c47dfacc2ccbfeb. Each ordered part verified, archive reconstruction and all manifests exact, compare.py replay yields identical CROSSCOMPARE.json without a target rerun. No dedicated source clone in author archive; pinned source bytes and exact source audit included. Selection addendum separately frozen c3c5e5b4f07c711ba76e6a91161fe7a875c1c4545a0720777a250f8cc2997c94.

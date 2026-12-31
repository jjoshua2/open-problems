# Restore complete certified helium evidence

The compact archives contain immutable scientific data and reproducible code, not just a numerical endpoint. author-compact.tar.gz includes every prelocked source input (including the original prior proof.tar.gz, independent-audit.tar.gz, and exact stronger-pole source), fixed design, source/candidate/prelock hashes, source basis.json (179 exact normalized vectors and shifted derivatives), candidate-coordinates.json, exact 766-term candidate-trial.json, final candidate-cert.json (complete exact grouped norm/energy/shifted residual terms and directed intervals), exact results, controls and logs. The only author manifest-covered omissions are the two frozen **proposal** S/R matrix streams:
- pilot-cells.jsonl.gz (2,744 cells, 1,724,165 bytes, SHA256 c9e80ef6a8ce955919e920ef2770948e6e84725d09a9fbe23eecdf7385fbb74b);
- remaining-cells.jsonl.gz (13,366 cells, 4,949,158 bytes, SHA256 b18c933fe25a7a4314d681f828779865054f80ccbdad4d75465af65572e71cb9).
Their original compressed SHA256, uncompressed streams SHA256, and each exact serialized cell SHA256 are in moment-cell-digests.json.gz. Complete census 16,110 unique lower-triangle keys of 179 basis directions. Both full compressed streams remain byte-for-byte in the untouched author full tar identified by FULL_ARCHIVES.sha256. No unsupported external coefficient or source is required.

peer-compact.tar.gz retains every file covered by PEER_FINAL.sha256 and FINAL.sha256, including all three independent exact grouped coefficient tables and the coordinate/basis membership and author-comparison receipts. Both compact packages omit the redundant unpacked archive/ and unmanifested Python bytecode caches, since the original authenticated archives required to reconstruct archive/ are present under inputs/. Original full author tar left byte-for-byte unchanged; full peer tar includes all scientific evidence, extracted prior inputs and all manifest-covered files (only Python bytecode caches excluded). The owner-side complete original full tars are named in FULL_ARCHIVES.sha256; compact packages do not claim those binary bytes are inside them.

## Independent rigorous replay directly from fixed candidate (no Ritz optimization)
Use a fresh Linux working dir, Python 3.12+ with SymPy, Node, and 2CPU/2GiB AS (original peer took ~9m17s, independent memory313,428KiB). From archives directory:

    mkdir -p replay
    tar -xzf author-compact.tar.gz -C replay
    tar -xzf peer-compact.tar.gz -C replay
    cd replay/helium_FC_ratio_residual_peer
    sha256sum -c SHA256SUMS
    sha256sum -c PEER_PRELOCK.sha256
    sha256sum -c PEER_FINAL.sha256
    sha256sum -c FINAL.sha256
    # Use a fresh scratch copy before executing, because replay scripts regenerate reports.
    mkdir -p archive
    tar -xzf inputs/proof.tar.gz -C archive
    tar -xzf inputs/independent-audit.tar.gz -C archive
    # on a Linux machine choose two actually available cores, here 0,1
    (ulimit -v 2097152; timeout 7200 taskset -c 0,1 python -B -u verify_peer.py)

verify_peer.py authenticates prior source, independently reproduces old exact lower/upper and same-symmetry pole, reconstructs the accepted exact basis coordinates and aggregate, recomputes all full continuum analytic norm/energy/squared residual coefficients and interval endpoints from fixed trial. It does not call an eigensolver or generate new coordinates. All numerical proposal cells are unnecessary for the rigorous energy proof of the frozen rational trial. Fresh wall-time/receipt manifest will necessarily differ. Existing frozen exact certificates may be compared against fresh directed enclosures; keep the original immutable archive.

## Original author matrix archival verification
For original exact compressed bytes extract owner-held helium_FC_ratio_residual_author.tar.gz after verifying FULL_ARCHIVES.sha256, or copy only its two frozen stream files into a scratch copy of the compact author directory. Then sha256sum -c FINAL.sha256 and sha256sum -c moment-prelock.sha256 match every original item. Without those streams, sha256sum -c FINAL.sha256 --ignore-missing verifies all included original entries and precisely the two named matrix streams are absent.

Alternatively reconstruct only the exact **archived** matrix cells, no eigensolve or new candidate:

    python restore_moment_cells.py replay/helium_FC_ratio_residual_author --regenerate --output reproduced_cells

This script checks frozen basis/candidate prelock, safely restores old prior inputs if needed, recomputes all 16,110 analytic exact S/R cells from the frozen basis and matches every raw JSONL line digest and entire uncompressed stream digest. It intentionally produces a deterministic new gzip wrapper; regenerated compressed-byte SHA may differ from original due to gzip metadata, but all uncompressed exact cell data must match. Verify original compressed streams without performing calculations:

    python restore_moment_cells.py ORIGINAL_AUTHOR_DIR --check

Original author and independent full receipts have been preserved rather than relying on a fresh numerical fit to reproduce any historical hash. If a **fresh author numerical proposal replay** is wanted for methodological study only, its full run.py and exact source are included; it is not needed to validate this certificate. A new execution would have different timings/gzip metadata and should not overwrite frozen evidence.

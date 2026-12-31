# Strongest exact directed frozen-certificate thresholds for two P30 Holstein couplings
Independent exact FULL PASS for both archived frozen witnesses, no new fit or solver. Original fixed predeclared proofs retained. New grouped exact monotone search recomputes WQ and all threshold-dependent Young charge terms; each final raw full replay independently verified, next higher grid 2^-48 threshold fails an invariant interior row by exactly one tick each. All final rows nonnegative (two equal in each) and all exterior Q guards strict. All12 baseline/final row/charge/outside streams and all43/42 exact midpoint decisions match independently. Strongest endpoint for the exact unchanged directed proof grid, not exact E0 equality or proof no stronger ansatz/split exists.

| g | L exact | U decimal | width approximate |
|---|---:|---:|---:|
|1.40712|−298300513339473/70368744177664|−4.238166707528|.00093854900942809t|
|1.51987|−682999920186379/140737488355328|−4.852618639671|.000387678460598107t|

Gains .00039474346257190973t and .0004936818684018931t, both pass fixed material gate. Not FP32 yet. Exact outward lower display −4.239105256538 and −4.853006318132. Author wall141.683s aggregate conservative676972KiB, independent wall189.09s peak parent249060KiB. Author FINAL1715761cf7838ae53e35cbe978f19d53189cbabe193edd537954e3b5db0caded, peer PRECOMPARE4b2478f987941cdbd5a0a9ddf77aec62c78a99fd7db85e4a2095a9d0dd31b9bd before first author comparison, PEER-FINAL c3b491e96ad22bb82e26a35955a87010048ec7c61ae0ab767701342cda48c318.

## Complete reproducible evidence, content-addressed reconstruction
The complete original author tar SHAef47e6776f1fa2d7d49c4d9082a74bb7c0a7e3a98aa4d0653806de0cb154e9e8 and independently archived peer tar SHA90b02d7ff305a18359083cf0c2286900f34431540a80d856b0bfc86e16d03d42 are preserved locally. For repository storage the replay-reconstruction package removes only byte-identical prior archive duplicates (20 source paths) and hardlinks duplicate new files in copied evidence. Every removed file's expected SHA256 and exact archive-relative source path appear in prior_duplicate_map.json. All remaining files, code, receipts and final raw row streams are included. Both reconstructed original FINAL manifests verified after actual archive extract and restore.

1. Concatenate parts of this replay archive in lexical order, extract to dedicated directory.
2. Download and concatenate the immutable prior archives [g1.40712](https://github.com/jjoshua2/open-problems/tree/968359004f543cd361f909fc26dea57cbd040d5f/research/certified-Holstein-P30-g140712-window-strict-reconstruction), SHA9556d1974d13dde2e1b4758a428239764c0cc03b22d4725b944394ea82ee5388, and [g1.51987](https://github.com/jjoshua2/open-problems/tree/983d833fb84b7cc5520df58eca0708b238d07542/research/certified-Holstein-P30-g151987-window-strict-reconstruction), SHA5e9fe176a26e5b70be4f436308fee3e02ac5fa84c3b6db09a4e3d27dcf48cbae; extract separately.
3. Run bundled restore_prior_duplicates.py with the two extracted directories as arguments. Verifies SHA per path and reconstructs exact prior bytes.
4. In author and peer restored directories verify original FINAL.sha256 / PEER-FINAL.sha256 with sha256sum -c before replay. All immutable original receipts remain byte-for-byte unchanged.
90668cb195bdac1fbd806449df699617f6048d509d262472ac7d95d91865d1b8  threshold_reconstruction_1952.tar.gz

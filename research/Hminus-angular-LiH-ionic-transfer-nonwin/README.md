# Fixed 269-function H− angular-ordering / LiH ionic-floor trial: independently replayed NONWIN

**Decision:** both prespecified scientific objectives miss. Controls and the frozen-state independent replay pass; no H−/He angular ordering, new physical-state ledger row, LiH ionic-threshold transfer, or QMBL score is claimed. This is an auxiliary fixed-nucleus Coulomb test, not a new molecular calculation. The outcome is archived to make the failure reproducible rather than tune thresholds after seeing results.

## Fixed experiment

- Full nonrelativistic fixed-infinite-mass two-electron H−, Z=1, total hartree, no ECP or finite nuclear mass. Hill's one-bound-state result and the HVZ continuum threshold give the fixed spectral pole β=−1/2 Ha. The original design, source references and prior He/Li⁺ comparison are inside both evidence archives.
- Frozen symmetric Hylleraas dictionary (1+u/2), two fixed rational exponent pairs (1,1/4) and (3/2,3/2), shell limits 10 and 6, 269 functions. One 80-digit generalized Ritz solve, coefficients rounded to denominator 10^36. No scan, retry, refit or adjusted gate.
- Author computed exact first-derivative G/H and independently enclosed directed residual/moments; peer used the physical distance-coordinate operator and different half-domain exact moment integration. All 36,315 triangular matrix pairs and both H action directions independently checked. Exact residual calculated as direct norm and independently via norm of Hψ minus μ²; independent intervals overlap. The trial q and source manifest alone were passed to the peer after prelock. The peer froze its comparison before receiving author outcomes.
- Reservation [2bf2145f](https://github.com/jjoshua2/open-problems/blob/2bf2145f6582af70d63af62739914613dc01ad71/claims/X-Hminus-He-LiPlus-angular-LiH-ionic-transfer.md), handoff 77948fc3e037c62f2b0475708cc0e917b675f51a, prospective design SHA256 8fe41297876a023d2d920a1fddeb7353c75f4284a973643fc96ea87ce608301b. Initial author/peer executors were read-only and stopped without target arithmetic. Writable replacements ran the same fixed scope.

## Results

Rounded trial descriptors (not ground-observable exact values):

| Quantity | Frozen trial or directed enclosure | Gate | Decision |
|---|---:|---:|---|
| Energy μ (Ha) | −0.527749292232699 | μ_hi ≤ −0.52774 | PASS |
| Residual variance (Ha²) | 2.94529132929523×10⁻⁵ | ≤ 8.1×10⁻⁷ | NONWIN |
| Mean cosθ | −0.105150101171512 | ≤ −0.109 | NONWIN |
| Trial obtuse-event probability | 0.578264333405717 | ≥ 0.582 | NONWIN |
| Trial cos variance upper | 0.317843362296056 | ≤ 0.33 | PASS |
| Ground cosθ enclosure | [−0.359897966134, +0.157641616845] | upper < −0.066007147 | NONWIN |
| Ground obtuse fraction enclosure | [0.382843692437, 0.761710724416] | lower > 0.548253184 | NONWIN |
| Scoped Temple floor L (Ha) | −0.528810685549 | ≥ −0.52780 | NONWIN |

The trial has a good variational energy; its residual RMS is ~0.005427 Ha. With the same β and μ, the lower-bound target would need variance at most ~1.40710×10⁻⁶ (about 20.93× smaller) and the angular sufficient variance gate would need ~36.36× reduction. Trial angular moments also miss the locked input thresholds; a lower variance alone would not make every preregistered gate pass. This teaches a real method distinction: minimizing Rayleigh energy does not automatically minimize the full-domain residual needed for a physical-state certificate. A separate residual-oriented design might be worthwhile; no such experiment has been run or reserved here.

The floor miss explicitly prevents the planned +0.09720 Ha substitution into either matched LiH ionic-channel comparison. Neither original U=−7.948349049728 / Li⁺ L=−7.292776419183 nor currently registered matched U=−7.997351943939 / Li⁺ L=−7.280131107619 was changed. No inference about neutral dissociation, ionic population, finite-mass isotopes, universal Z monotonicity or spatial order.

## Immutable evidence

Author hard budget 1 CPU, 45 min, 1.5 GiB, 256 MiB; actual 1468.261 s, peak 217080 KiB, exit 0. Peer actual 664.314 s target, peak 242680 KiB, ~31 MiB scratch, exit 0, independent preflight 38.16 s. No GPU. Frozen author PRELOCK 61c452b5976be774a20b170bf9bd61c9cd0775428fe929d3b66ee0ff03de6601, candidate manifest 2b73ec92b0dbb43b80b00e4a9e344e84c4ef9d3944333d95a971b2decf7a6505, FINAL c40e8cdb1bd869c46dba276cd28ccf79e9b9e3c438e37ec638c60931c972077a. Peer PRELOCK 97bc46743847efd8daf619527acb1e3c164426f3eb7c77dd0b3f3d4573214eee, PRECOMPARE 9797f6e855cdcac8be3bbd9908032f0ea6d06b7dec2455540702abbaf8421526. Raw author RESULT SHA256 3fc3051e80794fcc41d38b971b2ea4a640c136169cde2a851914dbb33b55227c; peer result 2b304868b89ab0820f5808b0aeaaddc373e35e1683f61bef94ece6e9f2e73054.

Author compact archive reconstruction checked all 48 original files byte-for-byte, including saved source, q, exact directed outputs, prior controls/inputs, exact G/H regenerated without an eigensolve, and original failed setup/transport controls. Full original 10,591,800-byte author archive remains in custody, SHA256 788ffdf1cc672ed117ca94dc35fa9d0b71d48da2701dc8de21d65b74dffe1246. Compact 4,733,364-byte archive SHA256 4a41cb3f6fa8a75104a6c9d2e127da073471691e9a371de46f32a9c2a656faf2. Verify author/TRANSPORT.sha256, concatenate author/part-000..009 in lexical order, verify the combined SHA, extract xz tar, read its README and run the included restore.py against a checkout containing the immutable pinned research-index Git objects. It restores raw exact matrix and archived controls, not fitting or performing a new target calculation.

Peer compact archive 4,521,962 bytes SHA256 5384f51dbe303939350fa52d43da0c422158003e9ae4407339900f4754068242. Nine parts (≤512 KiB) and transport manifest are in `Hminus_angular_LiH_peer_fresh_capsule/`. The independently generated archive restores all 41 PRECOMPARE manifest entries and PRECOMPARE itself; only the separately pinned Git checkout is omitted, all required input snapshots included. The actual restoration receipt is RESTORE-CHECK.log.

After both directories are restored side by side as `Hminus_angular_LiH_author_fresh/` and `Hminus_angular_LiH_peer_fresh/` next to the peer capsule, from the capsule run `python3 compare.py` (write output in a disposable copy). Exact independent result: all 36,315 triangular pairs in each of G and H agree, both directions; normalization factor 1, raw N, H and μ exactly equal; all six directed interval pairs (C, C², p, variance, direct residual, and H²−μ²) overlap, every final 10^-12 endpoint and gate agrees. See [COMPARE.json](Hminus_angular_LiH_peer_fresh_capsule/COMPARE.json), hash 0c66ec5cc896d9ab13ec9bb2f4a936051bcaf48f30ad66d3ae15a2b8be5821ea. No molecular transfer. The historical and active margins are unchanged at 0.030572630545 and 0.092220836320 Ha respectively.

Peer archive reconstruction from its capsule directory:
```sh
sha256sum -c TRANSPORT-FINAL.sha256
sha256sum -c PARTS.sha256
cat peer-original.part-* > peer-original.tar.zst
sha256sum -c COMPRESSED.sha256
mkdir ../Hminus_angular_LiH_peer_fresh
tar --zstd -xf peer-original.tar.zst -C ../Hminus_angular_LiH_peer_fresh
(cd ../Hminus_angular_LiH_peer_fresh && sha256sum -c PRECOMPARE.sha256)
```

Both nonwin archives retain the exact rational results; the displayed decimals are explanatory rounding, not new registered endpoints.

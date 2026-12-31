# SOC119 frozen complex bath transfer — author exact PASS, independent replay pending

Single reserved proposal 4b9508c101342f56dde5b2c2d584271bcb9ad613, claim X-impurity-SOC119-frozen-complex-bath-transfer; postreservation clean audit 64d97e29260ebf765464c005ccb1f478cccad197cd0c1e42c8f575b1251584f7. Independent design PASS 2555f2a348b9f6bad4b007903b570e5a201ac93931c68f0c0a876099e8d22ce2.

| Exact lower scope (eV) | all Fock | conditional fixed N438 |
|---|---:|---:|
| Matched scalar row and retained | -1309.0746629331 | -1309.0746629331 |
| Same transferred bath vector row | -1308.1926174791 | -1308.1926174791 |
| Fixed transferred retained | **-1308.0678185091** | **-1308.0678185091** |

Primary gain 1.006844424 eV over matched scalar, margin 0.006844424 over preregistered 1 eV target; deficit to published nominal DMRG -1305.3902308399847 is 2.6775876691153 eV, within 4 eV gate but not a certified width or upper. Retained spin-flip/pair-hopping contributes 0.124798970 eV over identical vector row comparator. No per-spin/block charge restriction, phase, exact gap, FP32, variational or official leaderboard claim.

Raw official source actual SHA1 blob a9c9d90b357469a5f48cf4b5d105f033d8d6b926, 3,192,680 B, exact source/HDF guards and donor19 replay checked. Real-energy Hermitian part, actual omission bound 0 and single reserve 1e-10 eV covers source interaction discrepancy205/140737488355328. Fixed noSOC19 donor chemical potential and interpolation law, 714 complex main components, 2142 reconstructed exact complex terms, original physical bath families and true pseudo-spin roles. No tuning. Four comparisons complete local N0..12 each all4096 bitmasks (16,384 rows), exact strict positive integer weights, all first witness attempts pass. Both complete 720-global-rank exact Hermitian congruence sequences, all first ticks pass, exact count at every rank, complete streamed Schur and pivot receipts. Scope conditional N438 kept separate, unlike unrestricted all-Fock result.

Both-class first16 rank pilot 4.799s scalar/3.467s transferred, 924-row pilot 0.0806s/0.1030s; forecast860.0609s below bound1650s. Single author execution 293.646s Python / 294.739s shell, peak168640KiB, 2CPU30m1.5GiB, exit0. All checks preserved. Compressed full scalar and transfer Schur/rank receipts are 73,422,981 and 75,127,311 bytes, total148,550,292 B, below 512MiB. Supplementary frozen negative controls PASS (wrong conjugation, underestimated magnitudes, role map/total-only, missing sector/zero weight/inflated duplicate rank/bath pole, wrong rounding and exact streamed global rank census). No candidate rerun.

Author source run.py SHA256 7cf89b135beb78e7143f214bfb886c172fc6a6e93d83283972d912c369c04c71; prelock 752c8d73364cf3a676859848d0ec53b3ce214b71cccabec29f911605d75b7276; result SHA256 12af8d3646a01557cc0f26b25f956ac8735231f017d020f391b58b0a30119577. AUTHOR.sha256 201d22a1192e338377935f6c4bbf630c1e27f3f9fdb34bf33f2ce2c282d5916d unchanged. FINAL.sha256 includes this summary and negative controls. Independent replay must regenerate from literal source and independently check every endpoint, not treat author numerical proposal as oracle. No external/index edit.

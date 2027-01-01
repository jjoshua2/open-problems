# ENT18 fixed-final-witness independent replay: PASS

**The existing 18-site entropic lower bound is independently reproduced on all 14 listed triangular Heisenberg QMBL cells.** Credit remains with the original Claude proof. No new wavefunction, endpoint gain, variational score, state identity, or official leaderboard acceptance is claimed.

| Quantity | Actual result |
|---|---:|
| Original author raw numerical floor (spin convention, J1/site) | -0.5679683393195255 |
| Independent raw numerical floor | -0.5679683393193266 |
| Absolute raw difference | 1.98950278723409e-13 |
| Same downward bound, exactly as a decimal rational | -1419921/2500000 = -0.5679684 |
| Literal finite geometries | 10 periodic + 4 open, all PASS |
| First/second pass regeneration | 28/28 blocks, RNG states and frame/error bit digests verified |
| Actual final proof | 1040 unique digest events, 1264 phase guards, 9 final sectors |
| Elapsed fixed replay | 2667.171 s (44m27s) on four CPUs; 2.7004 sampled core-hours |
| Peak monitored RSS / VM | 5,408,764 / 5,821,860 KiB |
| Predicted maximum phase bytes / ceiling | 6,707,476,992 / 6,979,321,856 |

## Scope and provenance

Original [author WITNESS-18 description](https://github.com/jjoshua2/open-problems/blob/67d86433c61e679415318bf4c18567c526954bb1/research/triangular-bounds/lower/entropy/WITNESS-18.md), original numerical proof and source commit 67d86433c61e679415318bf4c18567c526954bb1. Fixed source NPZ SHA256 8c1084a23464c7a26e98741840869f48d6b688d3a8182962f5f51d283bb87c17. The rebuilt final float64 witness was verified directly, without optimization or new output: L18_final_float64.npz, 518,678,536 bytes, SHA256 2e595dd71dccd91f835eddb53229a9a2881c0a609d5c21f382dc23bf8e4598aa, unchanged before and after. The original start was also preserved but not used. Claimed bitwise equivalence to the first historical half-precision final is the original author's report, not independently established; no such equivalence is needed to certify the rebuilt final by itself.

The original eager all-frame path hit the [documented capacity stop](../ENT18-original-fixed-witness-capacity-stop/README.md) before loading the final witness. The distinct successful replay uses the reviewed [lifetime-only sequential regeneration adapter](../ENT18-sequential-block-regeneration-engineering/RESULT.md), with exactly the original source arithmetic order, proof/error allowances and deterministic PCG/frame guards; it does not alter the mathematics. Original full IEEE binary64 matrix-product, polar/residual and trace error assumptions remain; this is an independent numerical replay of the same proof (not a different proof, exact-arithmetic certification, expert review, or Lean formalization).

The prior independent literal geometry proof checked all 35 entropy sites, D6 symmetry, 4 ordered overlaps and all 3N bonds on each periodic parent; for open rhombi the four-copy SU(2)-averaged transfer used exact internal and seam counts. The QMBL storage total is exactly 4N times the same S·S/site lower for the 14 matching original registry entries. Root separately verified every exact total against the original registry; no new historical rows or values needed. [Fourteen exact cells and metadata](ROW-TABLE.json). [Root cross-receipt audit](ROOT-RECEIPT-AUDIT.txt) and [source](root_receipt_audit.py). This checks output consistency, not a third eigensolve.

## Reproduction and evidence

[Portable proof archive](public-proof.tar.zst) 902,919 bytes SHA256 e274814bff0f424bda5b34ec32c18438b852089a642eb7fcaccfeef15b8ef804; use `tar --zstd -xf public-proof.tar.zst`, then follow the included [portable archive instructions](PUBLIC-README.md) and verify `sha256sum -c PUBLIC.sha256` in the extracted root. It includes the exact original source, adapter, reviewed actual driver, geometry, all actual logs/digests/phase guards, result, and negative/control evidence. The portable manifest SHA256 970d42f4ffc217d38906337d4862b41b8d2e484c9c1d6d6842f1f66cf339113b; [redaction map](REDACTION-MAP.json) explicitly distinguishes 16 path/inode/temporary-access-only text changes and 19 byte-identical scientific key files. Historical native manifests retained for provenance, not substituted for the portable manifest. Native complete proof outputs (without copying the borrowed raw witness) restored byte-for-byte and retained with SHA256 0e06aa08f5b90428e2354c25ffffdc1d77ceb73e3d7543a5626b07dd78eefe68. Native PRELOCK e3ad36964a4aa5f090a451878c7deebad7f09fd12b4e3a4a4f6c5fb2b011b9c7; PRECOMPARE c6e4d0d724b2fe65813ff87691d961b1f063bdd5e62a4597cccfa00fd583a285; FINAL-AUTHOR 18f88beadf9f3b91d0911005be92e102226c6c1bb58f91aa3f7da1b1d3b51caf. Independent terminal review e7129f5df716d53e8522d5d3e91924c3bec8d59dd3aa36dc81d04000a7b88ac1 and verification 982b14d8da0512007bd6773fc15e069e586a390d44f5982bc61a22b2c2ba4185. Read [actual independent numerical result](NUMERICAL-RESULT.json) and [terminal review](FINAL-REVIEW.md).

The raw 519 MB final file is not bundled: obtain the exact authorized file using its hash before independently running the proof. Fresh review/prelock/authorization and original resource guard are mandatory for new runs. No public private-access links, no refit or output permitted; no missing original half-precision final reconstructed. Against the separate LeftToSolve FMP lower -0.568419 in the same exchange units, this existing verified bound is higher by 0.0004506 J1/site. However the independently replayed proof requires four CPUs, more than 2 GiB memory and ~44 minutes, and the witness is far larger than the LTS submission file limit. **Not competition-compliant**; no LTS submission or new upstream issue posted.

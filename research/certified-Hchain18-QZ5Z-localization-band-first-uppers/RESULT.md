# Sixteen first rigorous QZ/5Z hydrogen-chain upper bounds

**PASS: 16/18 fixed candidates qualify**, exceeding the preregistered 13/18 gate. Both independent separately directed weighted-Gram Gaussian determinant proofs were checked on every row, including the two exact nonnegative nonwins. Entire Cartesian family N=10,30,50, R=2,2.4,2.8, cc-pVQZ or cc-pV5Z. Fixed literal uncontracted H s exponents .7977 for QZ and .4655 for 5Z; normalized alternating-spin witness, exact finite Gram proof with kinetic, nuclear, direct and exchange terms. No numerical optimization, fitting, alternative selection, or ground-energy equality claim. This is a finite named-basis variational upper, not an all-electron continuum estimate or sampled leaderboard record.

| Instance | Upper, Ha/atom | Storage total upper, Ha | Existing lower, Ha/atom |
|---|---:|---:|---:|
| Hchain/chain_10_O_R2_ccpvqz | -198413897879/1000000000000 | -198413897879/100000000000 | -28741257/25000000 |
| Hchain/chain_10_O_R2.4_ccpvqz | -227015950539/1000000000000 | -227015950539/100000000000 | -1072917/1000000 |
| Hchain/chain_10_O_R2.8_ccpvqz | -28579878671/125000000000 | -28579878671/12500000000 | -992899/1000000 |
| Hchain/chain_10_O_R2_ccpv5z | -20386573363/1000000000000 | -20386573363/100000000000 | -28741257/25000000 |
| Hchain/chain_10_O_R2.4_ccpv5z | -81407392677/250000000000 | -81407392677/25000000000 | -1072917/1000000 |
| Hchain/chain_10_O_R2.8_ccpv5z | -7636879511/20000000000 | -7636879511/2000000000 | -992899/1000000 |
| Hchain/chain_30_O_R2_ccpvqz | -23884830433/125000000000 | -71654491299/12500000000 | -3580287/3125000 |
| Hchain/chain_30_O_R2.4_ccpvqz | -45329487867/200000000000 | -135988463601/20000000000 | -534809/500000 |
| Hchain/chain_30_O_R2.8_ccpvqz | -228627592491/1000000000000 | -685882777473/100000000000 | -992239/1000000 |
| Hchain/chain_30_O_R2.4_ccpv5z | -154334375449/500000000000 | -463003126347/50000000000 | -534809/500000 |
| Hchain/chain_30_O_R2.8_ccpv5z | -7595032139/20000000000 | -22785096417/2000000000 | -992239/1000000 |
| Hchain/chain_50_O_R2_ccpvqz | -7505593009/40000000000 | -7505593009/800000000 | -57245019/50000000 |
| Hchain/chain_50_O_R2.4_ccpvqz | -56618671197/250000000000 | -56618671197/5000000000 | -534479/500000 |
| Hchain/chain_50_O_R2.8_ccpvqz | -228622231003/1000000000000 | -228622231003/20000000000 | -992107/1000000 |
| Hchain/chain_50_O_R2.4_ccpv5z | -18794804617/62500000000 | -18794804617/1250000000 | -534479/500000 |
| Hchain/chain_50_O_R2.8_ccpv5z | -15150828481/40000000000 | -15150828481/800000000 | -992107/1000000 |

Two valid nonnegative trial upper candidates are not registered: Hchain/chain_30_O_R2_ccpv5z and Hchain/chain_50_O_R2_ccpv5z. Both exact nonwins retained in the full evidence; no replacement or omitted attempted result.

A actual target CPU 0.503259 s; B 0.505383 s for all 18, excluding reusable proof development, source/setup, generic qualification and independent review. All 67 A and 61 B actual controls plus three unrelated full N102 positive six-primitive proofs per lane independently evaluated. A and B actual native/outer receipt proof gates passed. A actual target independent review SHA256 169cd6f7b2ef0e651c94d8de672b72f89eb1db85bf1af03078c54a91c0f713bb; B 107434eefa9c8111dd73cdd38a2050dc06f5e90156e3623565e39a2d54f23ed0. All 18 crosscompared exact interval overlap, physical factor N, upward 12-digit rounding and current lower sanity. Crosscomparison SHA 4ecc07f75200cb51e7bac3523e7ae0eb095f90f28bf8287269a6075f9655a812; exact 16 rows c0e31a8e41213e9ceffb882e178a7f2608fcf99366ab9ca9e68afcd083a97b67; independent comparison note 6dfa2d69ae22cb3c3df42acf4debeb6611e5249acf4ea3120462efefd96aca41, followed by separate independent B proof PASS. Original claim 7151b1ad003e59a7a9d3f7090e69f7fd205f752f, original Hchain35 larger-capacity NONWIN preserved and not retried. Source main/pin 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, lower e62e795968c0c28c730a4c78d1324512d4bb8c86 unchanged.

Coverage 1,124 → **1,140 / 1,868 (61.0%)** paired explicit rigorous upper and lower. No previously registered bounds altered.

## Evidence and reproduction

Download all 42 sequential parts and both checksum lists:
```sh
sha256sum -c parts.sha256
cat part-* > Hchain18-final.tar.gz
sha256sum Hchain18-final.tar.gz
mkdir evidence
tar -xzf Hchain18-final.tar.gz -C evidence
(cd evidence && sha256sum -c ../files.sha256)
```
Expected archive size 2,656,987 bytes, SHA256 `1d25f37d84792e0e9d6ea2f1453ee49dd382f1d44d67ec5f774968c098ff332a`. Complete raw proof source, exact official model twins, generic/target outputs, native receipts, timings, alternative audits and comparison rows are included. Private locator labels only were redacted, with original and archived hashes recorded. This is AI-independent reproducible numerical certification, not human peer review.

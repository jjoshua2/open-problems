# Eight first rigorous upper bounds: polarized SC/BCC N27 continuum electron gas

**PASS: all 8 fixed continuum trials independently verified and matched**, seven negative and one positive finite upper (BCC rs3). The trial is a fixed normalized 27-electron polarized plane-wave determinant in the exact literal periodic Gamma simple-cubic or primitive BCC cell. The proof evaluates continuum kinetic and exchange exactly from integer momenta and rigorously bounds the complete neutral Ewald self/background term, with independent directed Gaussian splits and exact positive-tail bounds. No wavefunction optimization, reshaping of the Hamiltonian, phase claim, thermodynamic extrapolation, or sampled leaderboard result.

| Instance | Physical upper (Ha/e) | Storage total (Ha) | Existing lower (Ha/e) |
|---|---:|---:|---:|
| HEG3D/bcc_27_P_27_0_3 | 1531211209/270000000000 | 1531211209/10000000000 | -11259/200000 |
| HEG3D/bcc_27_P_27_0_5 | -169240657/3600000000 | -507721971/400000000 | -85669/1000000 |
| HEG3D/sc_27_P_27_0_10 | -490119577/10800000000 | -490119577/400000000 | -12779/200000 |
| HEG3D/sc_27_P_27_0_30 | -318573389/16875000000 | -318573389/625000000 | -7868503/300000000 |
| HEG3D/sc_27_P_27_0_5 | -7695189553/135000000000 | -7695189553/5000000000 | -86563/1000000 |
| HEG3D/sc_27_P_27_0_50 | -397480733/33750000000 | -397480733/1250000000 | -20410759/1250000000 |
| HEG3D/sc_27_P_27_0_70 | -577131251/67500000000 | -577131251/2500000000 | -592553/50000000 |
| HEG3D/sc_27_P_27_0_90 | -1811596343/270000000000 | -1811596343/10000000000 | -29033/3125000 |

The BCC rs3 positive upper is rigorous but loose and is registered only as useful finite coverage, not an estimate that the ground state is positive. All other trial uppers are negative. Both independent exact interval results overlap, each width <=1e-7 Ha total and independently same upward 1e-10 Ha storage endpoint divided by exact N=27. All prior lower sanity gates pass. Actual A target CPU 5.360593 s; B 12.055686 s across the eight fixed candidates, excluding setup, generic tests and independent review. No wavefunction optimization.

Original failed source attempt c3abf2b22d258b67a07715f892f7d791f1b5d5dc preserved at31f5e2ae7c58a10172fb6463c227c9261e6feca2; new distinct claim8dac699e5666179907ef8afe00352b7146dfcf5e authorized fresh complete A and B native proofs after separately reviewed Counter-to-dict type-boundary correction. The old strict validator and all 46/47 actual controls retained. Both fresh generics plus both independently reviewed historic donor calibrations passed. No reuse of old runtime authority.

Independent A actual target proof review SHA256 6f90d39f856b8afb9f57a0302a919e858918f9f11bece19e14f07d839e34fce3, all 4,820 directed enclosures contained; B actual independent 130-digit review 369ca0f0a35e3e617ff0d6154bfc57106407445996c2976ec572f1cfc87430e7. Frozen crosscomparison SHA b9081ab54e1da0093c8c907225dbc6e1d804becbd3698521ce0f9c4d6bd722be, independent comparison note 870e97fa5762ac878033ec26552313f337082e5ac1aeffaf790c25dc0d15b21d (crosscomparison froze pending B independent review; subsequent independent B review PASS). Actual A/B external receipts b54583ba2c4ec0371e5dd88760a7b3daee08d6030d73e5e265dea8c60417ef93 and 42d4739f62c96c2764b8338d88816e50de50d7395ffbaf1db7526a084d98e4b8, both native0. Official literal model main/pin05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, lower e62e795968c0c28c730a4c78d1324512d4bb8c86 unchanged. Coverage 1,140 → **1,148 / 1,868 (61.5%)** paired rigorous bounds.

## Reproducible evidence
Download all 36 parts and both checksum lists:
```sh
sha256sum -c parts.sha256
cat part-* > HEG8-final.tar.gz
sha256sum HEG8-final.tar.gz
mkdir evidence
tar -xzf HEG8-final.tar.gz -C evidence
(cd evidence && sha256sum -c ../files.sha256)
```
Archive 2,281,872 bytes, SHA256 `70b62b94fd2fe695517a89d40974c005076ae05f25c06dcf9a1744ab6c833635`. Full raw proofs, source/cell/donor metadata, full calibrations, controls, per-row exact intervals, independent evidence and actual receipts retained. Restore the 64 byte-identical duplicate immutable source roles omitted from the two stages using DUPLICATE-COMMON-RESTORE.json, copying from the corresponding common paths and verifying SHA256. Only private locator text labels redacted with original/archived hashes recorded separately. Independent AI and exact numerical replay, not human peer review or official leaderboard acceptance.

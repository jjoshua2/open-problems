# Thermal HEG p0130: verified combined exact interval

Independent proof work for LeftToSolve p0130 (not an accepted result), spin-unpolarized cubic continuum thermodynamic limit at r_s=2 and T=T_F, units Ha/e. Final exact interval [-820293/1000000,-6955687/10000000]; raw directed lower -0.820292597984950211333458491457889782768486082443416009620773 and upper -0.695568795823439571400583070717770861595676000721... . No finite QMBL transfer or energy ledger change. The final run.py SHA256 42011133a0fa5f8abeb58a39c36f2422757e069be74a85fd1931e0195f9b8c63, 37497 bytes; final neutral README SHA256 37ee364032357a540be0213571f90bdbb3460bae5e1aa06caff994b28963f75e, 21478 bytes; claim.json SHA256 9356a68e8fafc7700264fe88061af7dee2265bd2edd10c98f7a2c57cc8814d95, 40 bytes. README wording was updated after cold replay without changing any code or claim. Both complete one-core cold runs under hard 2 GiB AS with 590s timeout: author 347.908931195s, independent 342.555022918s, both peak640896KiB RSS, Python3.12.16/mpmath1.3.0, exit0, no external data or network. Component audits (lower and upper) independently passed before combined review. Author receipt is chronological and predates the independent combined pass; INDEPENDENT_COMBINED_AUDIT.md records final pass. 

Most recent pending comparison at freeze was [-.8206841,-.695515], versus our own older [-.821513,-.694402]. Distinguish reported pending endpoints, raw values and accepted results. See final README for credited sources and proof. Lower uses perspective convexity, complete rank tail and Gaussian complex-strip norm. Upper uses direct signed radial Fredholm entropy integration, Parseval polynomial control, trace moment improvements and rigorous interval tails. Exploratory upper screens and corrected lower fallback are retained; **LOWER_INITIAL_PROVISIONAL.md**, **lower-initial-provisional.py**, **lower-initial-provisional.log**, and **lower-aborted-pre-fix-retune.log** are obsolete exploratory artifacts *not certified and never used in the final claim*. No upstream issue or result status implied. All raw proof files are immutable.

Combined archive: concat combined-archive.tar.gz.part0, part1, part2 in ascending order (raw bytes), SHA256 febeae4510f5530c827b196b62185e3bda1802447336843c8f971f0f1a8be8b6, 86383 bytes; gzip/tar with deterministic sorted paths, includes final evidence and complete selected/obsolete component records. Upper-only full research archive (see UPPER_MANIFEST.md): concat parts0..3 raw bytes, SHA256 e18328402f9538e2b6a27f57fb5d2b327c25908dbbe37621707693487e4702e6, 104176 bytes. All exact files and test results:

- `COMBINED_AUTHOR_RECEIPT.md`: `e799ce403769e08a398fa094459a3ac8bb3e8450`
- `INDEPENDENT_COMBINED_AUDIT.md`: `3a0383fe2f4cdf391929edc600ddb936663ab713`
- `INDEPENDENT_LOWER_AUDIT.md`: `fdcd57f93cc7635d16a8237e8fc89adfc954e869`
- `INDEPENDENT_UPPER_AUDIT.md`: `7785c000039c7f13207872d88d61d3729a982f57`
- `LOWER_FALLBACK_AUDIT.md`: `7e0342a470490967b644ad4b7cb957a628bcb75a`
- `LOWER_INITIAL_PROVISIONAL.md`: `02aa888986010673e25adf413d92594465d95db6`
- `LOWER_SELECTED.md`: `af0b14e345c4d2697714c250ef3c5a6b82da6d13`
- `LOWER_STRIP_CORRECTION.md`: `662a7292062c1dfd1321c33bb788f82cf9743b24`
- `README.md`: `3be2315c63f0504a9e7514afee0fa37859cc05ab`
- `UPPER_MANIFEST.md`: `e5c8405162192981785915ff55a026710b9b9e42`
- `UPPER_PROOF.md`: `3281dd179aa118993767cfb1362b6e77b90885bc`
- `UPPER_RECEIPT.md`: `557d9d61db5a0cb300386cb9915fba0dee2bd12b`
- `claim.json`: `8c016be44f61923b269d19d66fb1ca56bcc41a49`
- `combined-archive.tar.gz.part0`: `867db326c6f132d7d3e53d4e26aaceba93305a9c`
- `combined-archive.tar.gz.part1`: `f3584b8d999de4487c167183852e714754942530`
- `combined-archive.tar.gz.part2`: `fa62f7f142b503ca65926be3970ca13e80650c0a`
- `combined-claim-check.log`: `74634c29f74cace392cae4608ed787319cf6ddba`
- `combined-cold.log`: `60069a5d96ebd0ebb8b427c24b40cc5108e0675e`
- `combined-format.log`: `e71b82693040eace73c96311439eb08c8ce83557`
- `combined-stderr.log`: `e69de29bb2d1d6434b8b29ae775ad8c2e48c5391`
- `combined-time.log`: `767afb900ac50dfb9dbe2c657148b43cde99fd3b`
- `direct.log`: `91df3d95dd70c686c2cb4a360642bf1409df264d`
- `entropy.log`: `60787b42d397d4dd6fa0a84780720f8469f786f1`
- `fast.log`: `075b8f591d9c3cb36d780c0144d5caea7cdd2238`
- `independent-combined-cold.log`: `c242992e2a3500efa2c05c6e92e56c5f105b4569`
- `independent-lower-cold.log`: `ba339f7a47573cc13a2afa9dea240f58fd9b63fd`
- `independent-rank.py`: `72a948bc5ae33eaa86e394b55501fe8c4b3a1f4b`
- `independent-upper-cold.log`: `ad19305fa41afcf5d4046ebc063e8b0fc8ae303a`
- `lower-aborted-pre-fix-retune.log`: `4c7292ee8d8387b435db2275e2b78ab50ddde919`
- `lower-corrected-fallback.log`: `8e24659b132a73584e63a2325fbdf7f421ad587f`
- `lower-corrected-fallback.py`: `8211726b3c325b424a2fd8594f905014b4e2a3d2`
- `lower-initial-provisional.log`: `81072974af961cefaf2aba501395e90a86fc7b19`
- `lower-initial-provisional.py`: `3ec8f3891ffa13bb2e7d8808033247efa0d93af4`
- `lower-selected-author.log`: `ffdaaac13a88e0fdf2d6fd4219796d45c94f319f`
- `lower-selected.py`: `78179ba67ba0fc3f34145b80478546486d3a4e93`
- `moments_direct.log`: `2a78a38a4677764dafea0950eaf45f465968a467`
- `original.log`: `169504c207462a1c4874acde7aa8a3b1586b063a`
- `run.py`: `c9b1c6b6bc2f1d0f849cea02e8a67046e8f4609a`
- `spectrum.log`: `27551f8d9dc3b1afe2015e61ece228c80d8c678d`
- `upper-archive.tar.gz.part0`: `228db8072c7624a4e40697f2508466a14d6a2c35`
- `upper-archive.tar.gz.part1`: `872f365545291ff24f5565050fd63a95198fe9aa`
- `upper-archive.tar.gz.part2`: `63726b2d5aeee9b5028705345d7b7e90198dbbc9`
- `upper-archive.tar.gz.part3`: `a7e520189102b9af9adf2236746664709af20de5`
- `upper-direct-fallback.py`: `7c0a8afb5b0ab41bf2dc5dd4cad00ff8165f7362`
- `upper-final-cold.log`: `2f3dec282ab9093d3331d148128355d2192dfa7b`
- `upper-final-time.log`: `0ec4097fa51ffd529a44cfc5ede8aa7b423187e7`
- `upper_fallback.py`: `bada9821fd961313788d9b14a8a41f8d52fe13d3`
- `upper_final.py`: `0edd5cf5d52ec451abb9443552362e71084d6114`

# Which branches could be deleted

**Nothing has been deleted yet, and no agent should delete a branch from this list unless M asks it to.**

M approved deleting the 36 "Safe now" branches on 2026-12-23. All 36 passed a recheck that day, but the session that did it isn't allowed to delete branches on GitHub. To finish the job, run this in a clone of the fork that can push to it:

```bash
git fetch origin research-index && git show FETCH_HEAD:delete-36.sh | bash
```

[delete-36.sh](delete-36.sh) skips any branch that has moved or whose commits are no longer on the branch that keeps them. M has not approved the "Archive first" list.

- **36 are safe now.** Every commit on them is also on a branch that stays, so nothing is lost.
- **18 need archiving first.** They are superseded, finished or stalled, but hold commits found nowhere else.
- **144 should stay.** Open pull requests or the official data depend on them.

Why so many stay: upstream re-measures an entry by downloading its code and weights from the branch or commit named in the entry. Deleting a code branch before its pull request is settled can make the entry impossible to verify. 17 open entries name a branch rather than a commit (9 of them name `qmbl-heg2d-classic-transfer`), so those branches can't be renamed either.

A tag keeps a commit alive after its branch is gone. Tagging each branch in the second list as `archive/<branch>` would make all of them safe, and the commit links in this index would keep working.

## Safe now

| Branch | Last commit | Everything is also on | Open PR text that links the name |
|---|---|---|---|
| `heg2d-113p10-submission` | [`01f0388`](https://github.com/jjoshua2/open-problems/commit/01f03887e161510e51dfa481e94fad2b9d2e2a48) | [`heg2d-113p20-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-113p20-submission) | [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) |
| `heg2d-113p5-submission` | [`e2a2cda`](https://github.com/jjoshua2/open-problems/commit/e2a2cda48ec922a706210c9eaffa2f7854fb7259) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | none |
| `heg2d-114b10-submission` | [`3bedde1`](https://github.com/jjoshua2/open-problems/commit/3bedde16052bdd3060e26800295fe0c5d86a9c92) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | none |
| `heg2d-114b20-submission` | [`d958492`](https://github.com/jjoshua2/open-problems/commit/d958492a1bca37a0bdc274005ba2c32f3bc39e78) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | none |
| `heg2d-114b30-submission` | [`478376d`](https://github.com/jjoshua2/open-problems/commit/478376d6373c8df1a0f21325f6a0391a8afa500b) | [`heg2d-crowd30-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-crowd30-submission) | none |
| `heg2d-21p30-submit-rebase-20261222` | [`045c021`](https://github.com/jjoshua2/open-problems/commit/045c0217e3036293a2208e2282c774871fdd120f) | [`submit-heg2d-21-P-21-0-30-three-body-20261217`](https://github.com/jjoshua2/open-problems/tree/submit-heg2d-21-P-21-0-30-three-body-20261217) | none |
| `heg2d-26b20-submit-rebase-20261222` | [`85bf56a`](https://github.com/jjoshua2/open-problems/commit/85bf56a84e540663f10dfd78493c4c1c43aebaaf) | [`submit-heg2d-26-P-13-13-20-three-body-20261217`](https://github.com/jjoshua2/open-problems/tree/submit-heg2d-26-P-13-13-20-three-body-20261217) | none |
| `heg2d-37p30-submit-rebase-20261222` | [`9dadedc`](https://github.com/jjoshua2/open-problems/commit/9dadedcf0f02f7149ae518a44b509a7fc0b5a0ec) | [`submit-heg2d-37-P-37-0-30-three-body-20261217`](https://github.com/jjoshua2/open-problems/tree/submit-heg2d-37-P-37-0-30-three-body-20261217) | none |
| `heg2d-42b10-submission` | [`8cdfcef`](https://github.com/jjoshua2/open-problems/commit/8cdfcefeabf37d58b25ab55138049ae392e3a4e7) | [`heg2d-74b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-74b5-submission) | none |
| `heg2d-57p5-submission` | [`aaa03d3`](https://github.com/jjoshua2/open-problems/commit/aaa03d396a7f79f0f2e2642d28a369ae1abbe7db) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110) |
| `heg2d-69p20-submission` | [`5771296`](https://github.com/jjoshua2/open-problems/commit/5771296aa0f1f8011cb95002e2aecf445f6d1b13) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | none |
| `heg2d-69p30-submission` | [`d79a3d2`](https://github.com/jjoshua2/open-problems/commit/d79a3d2cd6e80c7918b598213dcf76dc2ae5846f) | [`heg2d-57p40-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-57p40-submission) | [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116) |
| `heg2d-69p5-submission` | [`f9eaf1c`](https://github.com/jjoshua2/open-problems/commit/f9eaf1c9b6dba37b0afe433fb04bcbfd00934779) | [`heg2d-114b5-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-114b5-submission) | none |
| `heg2d-74b10-submission` | [`68900f4`](https://github.com/jjoshua2/open-problems/commit/68900f498ffa4f3fdd2d9a3274a4afc6863a05ba) | [`heg2d-74b30-layer2-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-74b30-layer2-submission) | none |
| `heg2d-74b20-submission` | [`4812428`](https://github.com/jjoshua2/open-problems/commit/48124283334a00378aae9e085d4c500239625184) | [`heg2d-74b20-layer2-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-74b20-layer2-submission) | none |
| `heg2d-74b30-submission` | [`b04f24d`](https://github.com/jjoshua2/open-problems/commit/b04f24d6afe05a99feb9d55ae4e68245355da559) | [`heg2d-74b30-layer2-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-74b30-layer2-submission) | none |
| `heg2d-alt30-submission` | [`992818b`](https://github.com/jjoshua2/open-problems/commit/992818b5ee87249619a350a96e293a2b112404bb) | [`heg2d-crowd30-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-crowd30-submission) | none |
| `heg2d-capped-records` | [`8d95d6e`](https://github.com/jjoshua2/open-problems/commit/8d95d6e462a765877c80f000c2c5803e3f466b07) | [`heg2d-capped-draft-rescues`](https://github.com/jjoshua2/open-problems/tree/heg2d-capped-draft-rescues) | none |
| `heg2d-ext30-submission` | [`b32df4c`](https://github.com/jjoshua2/open-problems/commit/b32df4cfd4311add9abeb2335fe654ba7eb54eb9) | [`heg2d-crowd30-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-crowd30-submission) | [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) |
| `heg2d-rs50-angular` | [`a0fbb2f`](https://github.com/jjoshua2/open-problems/commit/a0fbb2fcefdc72bc8c14e9af46d13880cd8e0050) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-rs50-artifacts` | [`8e8c686`](https://github.com/jjoshua2/open-problems/commit/8e8c686586267155701e863c795d16bece04d3e8) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-rs50-grouped` | [`81442eb`](https://github.com/jjoshua2/open-problems/commit/81442eb8ebb1a1afa385968e6297d7fdffeacc17) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16), [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17), [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19), [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20), [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21), [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) |
| `heg2d-rs50-joint` | [`530701d`](https://github.com/jjoshua2/open-problems/commit/530701d0fa72449a00b614259d4f2fdc0849b83d) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-rs50-learned` | [`036299e`](https://github.com/jjoshua2/open-problems/commit/036299eae7f500f18c47ad73cf4222a52d339866) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-rs50-neural` | [`6692197`](https://github.com/jjoshua2/open-problems/commit/6692197e57a06bdf5a9e8d2d3338137eb6468130) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-rs50-neural-backflow` | [`7229d94`](https://github.com/jjoshua2/open-problems/commit/7229d94e05c57447de12e408615d793b104a213a) | [`heg-periodic-fields`](https://github.com/jjoshua2/open-problems/tree/heg-periodic-fields) | none |
| `heg2d-size-holdout` | [`ec92787`](https://github.com/jjoshua2/open-problems/commit/ec927875c85cb3be8b67426080a1327511f0ee8c) | [`heg2d-3710-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-3710-submission) | none |
| `heg3d-sc66b20-submission` | [`1ba40a5`](https://github.com/jjoshua2/open-problems/commit/1ba40a536235de38726808f76d0b5dd120ba1a81) | [`heg3d-sc66b5b10-submission`](https://github.com/jjoshua2/open-problems/tree/heg3d-sc66b5b10-submission) | none |
| `qmbl-heg2d-agp-singlet` | [`6048ff7`](https://github.com/jjoshua2/open-problems/commit/6048ff710b3bb9a7c0d72a53b41c94de901d80c3) | [`qmbl-heg2d-ode-combined`](https://github.com/jjoshua2/open-problems/tree/qmbl-heg2d-ode-combined) | none |
| `qmbl-heg2d-multi-agp-pfaffian` | [`f19ba49`](https://github.com/jjoshua2/open-problems/commit/f19ba49323bf8d0e821c17a6385087ff04878181) | [`qmbl-heg2d-ode-combined`](https://github.com/jjoshua2/open-problems/tree/qmbl-heg2d-ode-combined) | none |
| `qmbl-heg2d-sjb` | [`721d64c`](https://github.com/jjoshua2/open-problems/commit/721d64cbb833317e24d11cc24c0058c878fa7cd6) | [`heg2d-capped-draft-rescues`](https://github.com/jjoshua2/open-problems/tree/heg2d-capped-draft-rescues) | [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16), [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17), [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19), [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20), [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21), [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) |
| `qmbl-heg2d-spin-ext-three-body` | [`07db550`](https://github.com/jjoshua2/open-problems/commit/07db5500b24c793f56a1e0683d34e5b9ab784742) | [`heg2d-42b30-refit-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-42b30-refit-submission) | none |
| `qmbl-heg2d-spin-three-body` | [`f985022`](https://github.com/jjoshua2/open-problems/commit/f985022048d65bc16c46c1a51e2c1a7d4cad19f8) | [`heg2d-42b30-refit-submission`](https://github.com/jjoshua2/open-problems/tree/heg2d-42b30-refit-submission) | none |
| `qmbl-heg3d-modes-upgrades` | [`d3c82a7`](https://github.com/jjoshua2/open-problems/commit/d3c82a7e9926c31d32b1439338414a82b2a98a3f) | [`qmbl-heg3d-beyond-modes-css`](https://github.com/jjoshua2/open-problems/tree/qmbl-heg3d-beyond-modes-css) | none |
| `qmbl-heg3d-three-body` | [`c5395cb`](https://github.com/jjoshua2/open-problems/commit/c5395cba6d3c74b7f5e3351cebef5911f6d1c2f2) | [`qmbl-heg3d-sc66-sjb`](https://github.com/jjoshua2/open-problems/tree/qmbl-heg3d-sc66-sjb) | none |
| `submit-heg2d-42-P-21-21-50-extended-sjb-20261215` | [`b35b134`](https://github.com/jjoshua2/open-problems/commit/b35b134c5a70c9ad5b853ce284688214adafb699) | [`submit-heg2d-42-P-21-21-50-extended-sjb-nj-20261215`](https://github.com/jjoshua2/open-problems/tree/submit-heg2d-42-P-21-21-50-extended-sjb-nj-20261215) | none |

The links in the last column would stop working. The entries themselves would not be affected, because their code is pinned to a commit that stays.

## Archive first

| Branch | Last commit | Commits found nowhere else | Status | Idea recorded in |
|---|---|---:|---|---|
| `heg2d-2140-submission` | [`edc3625`](https://github.com/jjoshua2/open-problems/commit/edc3625aece6233328606414aa82c1ddba903e39) | 2 | superseded. Code for PR [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26), closed in favour of [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39). | [OVERTAKEN.md](OVERTAKEN.md) |
| `heg2d-21p10-submission` | [`a288ab2`](https://github.com/jjoshua2/open-problems/commit/a288ab2df15d7c7073da6bced04e824eb54bbf5a) | 3 | unclear. Its last commit says "pin only, not posted". No PR exists for this cell and no note says why. | [BRANCHES.md](BRANCHES.md) |
| `heg2d-rs50-official-verifier` | [`041cb4d`](https://github.com/jjoshua2/open-problems/commit/041cb4d3e17934e905e0ac3bb2c5c78ba81da186) | 2 | completed. The two full-budget runs finished. The state they scored has an uncapped term and is no longer used. | [FAILED.md](FAILED.md), uncapped term |
| `heg3d-periodic-fields-code` | [`c1af603`](https://github.com/jjoshua2/open-problems/commit/c1af60376eccc0a25cd740f0380b469383544694) | 2 | superseded. The 14-electron PRs now load later states ([#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) the 93-parameter field, [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) to [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) and [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) the modes and beyond-modes states). | [OVERTAKEN.md](OVERTAKEN.md) |
| `heg3d-planewave-firststates` | [`516ec5a`](https://github.com/jjoshua2/open-problems/commit/516ec5ae3ce59ab83be6c69d243fc789fe257ad8) | 1 | superseded. All six cells now carry Slater-Jastrow-backflow states in PRs [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) and [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) to [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128). | [BRANCHES.md](BRANCHES.md) |
| `heg3d-unified-code-604030` | [`7147abe`](https://github.com/jjoshua2/open-problems/commit/7147abebc0128a8dbd45c8fc4598c099e85b36c9) | 1 | superseded. PRs [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50), [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) and [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) now load the modes and beyond-modes states instead. | [OVERTAKEN.md](OVERTAKEN.md) |
| `hubbard-rect384-firststate` | [`a431c26`](https://github.com/jjoshua2/open-problems/commit/a431c268de00a9fe3cf427c49d74876104f392c4) | 1 | superseded. [#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85) was closed on 2026-12-22 in favour of [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138). #85 had passed two full-budget verifier runs; #138 is far lower but failed its convergence checks. The closed pull request [#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85) also keeps a copy upstream. | [OVERTAKEN.md](OVERTAKEN.md) |
| `qmbl-heg2d-4230-three-body` | [`a109e3d`](https://github.com/jjoshua2/open-problems/commit/a109e3d2f3629a399e578bc03ac77e7dacda92f7) | 1 | superseded. PR [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) now loads the refit on `heg2d-42b30-refit-submission`. | [OVERTAKEN.md](OVERTAKEN.md) |
| `qmbl-heg2d-rs10-three-body` | [`ba57927`](https://github.com/jjoshua2/open-problems/commit/ba57927598fb619acd7df81f89e99c29b5a4050c) | 1 | superseded. PR [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) now loads the periodic-field state on `heg2d-periodic-fields-code`. | [OVERTAKEN.md](OVERTAKEN.md) |
| `qmbl-j1j2-36-0.35` | [`c5fb8dc`](https://github.com/jjoshua2/open-problems/commit/c5fb8dc1473c7839806281bb44f811c0e0c016de) | 1 | superseded. The exact row from `qmbl-ed-j1j2-36` closed this cell. | [OVERTAKEN.md](OVERTAKEN.md) |
| `submit-heg2d-21-40-reciprocal-20261216` | [`d57adb2`](https://github.com/jjoshua2/open-problems/commit/d57adb26fe646afe60f5fd2a03646cddb494f549) | 2 | superseded. [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26) was closed on 2026-12-18 in favour of [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39). The closed pull request [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |
| `submit-heg2d-57-P-57-0-5-transfer-joint-sr-20261219` | [`ddb48ab`](https://github.com/jjoshua2/open-problems/commit/ddb48ab53da4ddaa779dc362cd3f43f2fe278ee0) | 1 | superseded. [#132](https://github.com/quantum-many-body-leaderboard/open-problems/pull/132) was closed on 2026-12-21 in favour of [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110). The closed pull request [#132](https://github.com/quantum-many-body-leaderboard/open-problems/pull/132) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |
| `submit-heg2d-69-20-transfer-gaussian-20261220` | [`06a7e66`](https://github.com/jjoshua2/open-problems/commit/06a7e663343079aabf195b29c97158cfebf3ae07) | 1 | superseded. [#113](https://github.com/quantum-many-body-leaderboard/open-problems/pull/113) was closed on 2026-12-21 in favour of [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137). The closed pull request [#113](https://github.com/quantum-many-body-leaderboard/open-problems/pull/113) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |
| `submit-heg2d-69-5-transfer-gaussian-20261220` | [`ae4a62f`](https://github.com/jjoshua2/open-problems/commit/ae4a62fb1b2afc23eec0d2b64c2d92beafd681a5) | 1 | superseded. [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111) was closed on 2026-12-21 in favour of [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136). The closed pull request [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |
| `submit-heg2d-74b30-transfer-spin3-20261218` | [`b750900`](https://github.com/jjoshua2/open-problems/commit/b750900dff24620719ef2e5f327f364ddfd15545) | 1 | superseded. [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78) was closed on 2026-12-22 in favour of [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95). The closed pull request [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |
| `submit-heg2d-rs50-20261214` | [`30d1237`](https://github.com/jjoshua2/open-problems/commit/30d123746c4e4ed10af3cf1d0868f46bd8290fc7) | 6 | superseded. PR [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) now carries the Coulomb-backflow state. This state has the uncapped term. | [FAILED.md](FAILED.md), uncapped term |
| `submit-j1j2-36-0.35` | [`0fb253f`](https://github.com/jjoshua2/open-problems/commit/0fb253f205809541b7cc0a38a902026f10c6c5bc) | 1 | superseded. The exact row from `qmbl-ed-j1j2-36` closed this cell. | [BRANCHES.md](BRANCHES.md) |
| `submit-tj-square-64-p-h8-j0p4-agp-stripe-20261218` | [`d866913`](https://github.com/jjoshua2/open-problems/commit/d8669137a77b455d6c7f36935bb04c81eab60ae3) | 1 | superseded. [#64](https://github.com/quantum-many-body-leaderboard/open-problems/pull/64) was closed on 2026-12-22 in favour of [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109). The closed pull request [#64](https://github.com/quantum-many-body-leaderboard/open-problems/pull/64) also keeps a copy upstream. | [BRANCHES.md](BRANCHES.md) |

## Branches that must stay, and why

| Branch | Reason |
|---|---|
| `chain22-det-firststates` | head of open PR [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) |
| `heg-periodic-fields` | main electron-gas research branch; holds commit 2b35a02, pinned by PR [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44); holds commit 695663a, pinned by PR [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) |
| `heg2d-113p20-submission` | holds commit 76ed867, pinned by PR [#114](https://github.com/quantum-many-body-leaderboard/open-problems/pull/114); holds commit 01f0388, pinned by PR [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) |
| `heg2d-114b5-submission` | holds commit 0975898, pinned by PR [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97); holds commit e2a2cda, pinned by PR [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96); holds commit aaa03d3, pinned by PR [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110); holds commit d958492, pinned by PR [#94](https://github.com/quantum-many-body-leaderboard/open-problems/pull/94); holds commit 3bedde1, pinned by PR [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) |
| `heg2d-114b50-submission` | holds commit 502db22, pinned by PR [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) |
| `heg2d-21p30-upgrade-20261222` | holds commit 8bf3503, pinned by PR [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) |
| `heg2d-26b20-upgrade-20261222` | holds commit 4095a4d, pinned by PR [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) |
| `heg2d-3710-submission` | holds commit 2a219a3, pinned by PR [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) |
| `heg2d-37p30-upgrade-20261222` | holds commit 8b86c4e, pinned by PR [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) |
| `heg2d-42b20-upgrade-20261222` | holds commit 346dc6c, pinned by PR [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) |
| `heg2d-42b30-refit-submission` | holds commit 6b5e5ce, pinned by PR [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) |
| `heg2d-57p10-submission` | holds commit 582d125, pinned by PR [#54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54) |
| `heg2d-57p40-submission` | holds commit a386247, pinned by PR [#115](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115); holds commit d79a3d2, pinned by PR [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116) |
| `heg2d-69p40-submission` | holds commit c15fd31, pinned by PR [#151](https://github.com/quantum-many-body-leaderboard/open-problems/pull/151) |
| `heg2d-74b20-layer2-submission` | holds commit 048978c, pinned by PR [#98](https://github.com/quantum-many-body-leaderboard/open-problems/pull/98); holds commit 4812428, pinned by PR [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) |
| `heg2d-74b30-layer2-submission` | holds commit 68900f4, pinned by PR [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) |
| `heg2d-74b5-submission` | holds commit deaba4a, pinned by PR [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92); holds commit 8cdfcef, pinned by PR [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) |
| `heg2d-90b30-submission` | holds commit 5dcdf10, pinned by PR [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) |
| `heg2d-capped-draft-rescues` | holds commit ceb592c, pinned by PR [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22); holds commit ceb592c, pinned by PR [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20); holds commit ceb592c, pinned by PR [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16); holds commit 8d95d6e, pinned by PR [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21); holds commit 8d95d6e, pinned by PR [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19); holds commit 8d95d6e, pinned by PR [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) |
| `heg2d-crowd30-submission` | holds commit 00423fe, pinned by PR [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141); holds commit b32df4c, pinned by PR [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) |
| `heg2d-periodic-fields-code` | holds commit 0a59166, pinned by PR [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47); holds commit 0a59166, pinned by PR [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) |
| `heg2d-planewave-firststates` | head of open PR [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) |
| `heg3d-fcc102b2-submission` | holds commit b8827a4, pinned by PR [#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126) |
| `heg3d-fcc178b2-submission` | holds commit 941876f, pinned by PR [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127) |
| `heg3d-fcc226b2-submission` | holds commit c5a1d44, pinned by PR [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128) |
| `heg3d-fcc54-firststate` | head of open PR [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) |
| `heg3d-sc114b05-submission` | holds commit 427b0fc, pinned by PR [#125](https://github.com/quantum-many-body-leaderboard/open-problems/pull/125) |
| `heg3d-sc114b2-submission` | holds commit 80a2119, pinned by PR [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) |
| `heg3d-sc114b20-submission` | holds commit 234947d, pinned by PR [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100) |
| `heg3d-sc162b10-submission` | holds commit 169c6ab, pinned by PR [#129](https://github.com/quantum-many-body-leaderboard/open-problems/pull/129) |
| `heg3d-sc162b20-submission` | holds commit deb6172, pinned by PR [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121) |
| `heg3d-sc66b2-submission` | holds commit a379e41, pinned by PR [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) |
| `heg3d-sc66b5b10-submission` | holds commit b0a32c0, pinned by PR [#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99); holds commit 455f157, pinned by PR [#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112) |
| `impurity-soc9-exact-mps` | head of open PR [#84](https://github.com/quantum-many-body-leaderboard/open-problems/pull/84) |
| `impurity-tbdmft19-exact-mps` | head of open PR [#119](https://github.com/quantum-many-body-leaderboard/open-problems/pull/119) |
| `impurity-tbdmft9-exact-mps` | head of open PR [#82](https://github.com/quantum-many-body-leaderboard/open-problems/pull/82) |
| `qmbl-ed-hubbard-4x4` | the official data cites its commit fa324eb for 2 exact Hubbard rows |
| `qmbl-ed-j1j2-36` | the official data cites its commit 9c42198 for the exact 6x6 J1-J2 row |
| `qmbl-ed-small-spin` | the official data cites its commit a437877 for 5 exact spin rows |
| `qmbl-heg2d-114-30-exchange-code` | PR [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) loads its code from this branch by name |
| `qmbl-heg2d-74-30-exchange-code` | PR [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) loads its code from this branch by name |
| `qmbl-heg2d-74b-transfer-spin3` | holds commit 77dc3fa, pinned by PR [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) |
| `qmbl-heg2d-classic-transfer` | PR [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) loads its code from this branch by name; PR [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) loads its code from this branch by name; PR [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137) loads its code from this branch by name; PR [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136) loads its code from this branch by name; PR [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) loads its code from this branch by name; PR [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134) loads its code from this branch by name; PR [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133) loads its code from this branch by name; PR [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131) loads its code from this branch by name; PR [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130) loads its code from this branch by name; holds commit 182250c, pinned by PR [#77](https://github.com/quantum-many-body-leaderboard/open-problems/pull/77); holds commit 6921a03, pinned by PR [#76](https://github.com/quantum-many-body-leaderboard/open-problems/pull/76); holds commit 1e0246c, pinned by PR [#75](https://github.com/quantum-many-body-leaderboard/open-problems/pull/75); holds commit 4d07187, pinned by PR [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74); holds commit f2bbaaf, pinned by PR [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66) |
| `qmbl-heg2d-ode-combined` | holds commit 851419b, pinned by PR [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) |
| `qmbl-heg2d-rs20-three-body` | holds commit ec04e98, pinned by PR [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) |
| `qmbl-heg2d-three-body` | holds commit 02b5cea, pinned by PR [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) |
| `qmbl-heg3d-bcc64-32-32-100-code` | PR [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) loads its code from this branch by name |
| `qmbl-heg3d-bcc64-32-32-80-code` | PR [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) loads its code from this branch by name |
| `qmbl-heg3d-bcc64-32-32-90-code` | PR [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) loads its code from this branch by name |
| `qmbl-heg3d-bcc64-64-0-80-code` | PR [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) loads its code from this branch by name |
| `qmbl-heg3d-beyond-modes-css` | holds commit bf9afdd, pinned by PR [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51); holds commit bf9afdd, pinned by PR [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50); holds commit bf9afdd, pinned by PR [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49); holds commit d3c82a7, pinned by PR [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65); holds commit d3c82a7, pinned by PR [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) |
| `qmbl-heg3d-sc66-sjb` | PR [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) loads its code from this branch by name; PR [#140](https://github.com/quantum-many-body-leaderboard/open-problems/pull/140) loads its code from this branch by name |
| `qmbl-holstein-polaron` | the official leaderboard cites its commit d81560f for 17 Holstein rows |
| `qmbl-other-families-records` | holds commit 509e2ba, pinned by PR [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68); holds commit 509e2ba, pinned by PR [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) |
| `schema-det-framework` | head of open PR [#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88) |
| `submit-heg2d-113-10-transfer-gaussian-20261218` | head of open PR [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) |
| `submit-heg2d-113-20-transfer-gaussian-20261220` | head of open PR [#114](https://github.com/quantum-many-body-leaderboard/open-problems/pull/114) |
| `submit-heg2d-113-5-transfer-gaussian-20261220` | head of open PR [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96) |
| `submit-heg2d-114-10-transfer-flat-20261218` | head of open PR [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) |
| `submit-heg2d-114-20-transfer-base-20261219` | head of open PR [#94](https://github.com/quantum-many-body-leaderboard/open-problems/pull/94) |
| `submit-heg2d-114-30-exchange-20261221` | head of open PR [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) |
| `submit-heg2d-114-30-transfer-flat-20261221` | head of open PR [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) |
| `submit-heg2d-114-5-transfer-flat-20261220` | head of open PR [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) |
| `submit-heg2d-114-50-transfer-flat-20261222` | head of open PR [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) |
| `submit-heg2d-21-P-21-0-20-rs20-three-body-20261217` | head of open PR [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) |
| `submit-heg2d-21-P-21-0-30-three-body-20261217` | head of open PR [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) |
| `submit-heg2d-21-P-21-0-40-three-body-20261217` | head of open PR [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) |
| `submit-heg2d-21-P-21-0-75-extended-sjb-20261215` | head of open PR [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) |
| `submit-heg2d-26-P-13-13-10-three-body-20261217` | head of open PR [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) |
| `submit-heg2d-26-P-13-13-20-three-body-20261217` | head of open PR [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) |
| `submit-heg2d-26-P-13-13-30-spin-three-body-20261217` | head of open PR [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) |
| `submit-heg2d-26-P-13-13-5-transfer-joint-sr-20261219` | head of open PR [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130) |
| `submit-heg2d-37-10-transfer-gaussian-20261218` | head of open PR [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) |
| `submit-heg2d-37-P-37-0-20-rs20-three-body-20261217` | head of open PR [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) |
| `submit-heg2d-37-P-37-0-30-three-body-20261217` | head of open PR [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) |
| `submit-heg2d-37-P-37-0-40-extended-sjb-20261215` | head of open PR [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) |
| `submit-heg2d-37-P-37-0-5-transfer-joint-sr-20261219` | head of open PR [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131) |
| `submit-heg2d-37-P-37-0-75-extended-sjb-nj-20261215` | head of open PR [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) |
| `submit-heg2d-42-10-transfer-gaussian-20261219` | head of open PR [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) |
| `submit-heg2d-42-P-21-21-20-rs20-three-body-20261217` | head of open PR [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) |
| `submit-heg2d-42-P-21-21-30-three-body-20261217` | head of open PR [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) |
| `submit-heg2d-42-P-21-21-5-transfer-joint-sr-20261219` | head of open PR [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) |
| `submit-heg2d-42-P-21-21-50-extended-sjb-nj-20261215` | head of open PR [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20) |
| `submit-heg2d-57-10-transfer-gaussian-20261218` | head of open PR [#54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54) |
| `submit-heg2d-57-40-transfer-gaussian-20261220` | head of open PR [#115](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115) |
| `submit-heg2d-57-5-transfer-gaussian-20261220` | head of open PR [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110) |
| `submit-heg2d-57-P-57-0-20-transfer-joint-sr-20261218` | head of open PR [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66) |
| `submit-heg2d-57-P-57-0-30-transfer-joint-sr-20261219` | head of open PR [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133) |
| `submit-heg2d-58-P-29-29-1-transfer-joint-sr-20261219` | head of open PR [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134) |
| `submit-heg2d-58-P-29-29-10-transfer-joint-sr-20261218` | head of open PR [#76](https://github.com/quantum-many-body-leaderboard/open-problems/pull/76) |
| `submit-heg2d-58-P-29-29-20-transfer-joint-sr-20261218` | head of open PR [#75](https://github.com/quantum-many-body-leaderboard/open-problems/pull/75) |
| `submit-heg2d-58-P-29-29-30-transfer-joint-sr-20261218` | head of open PR [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74) |
| `submit-heg2d-58-P-29-29-5-transfer-joint-sr-20261219` | head of open PR [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) |
| `submit-heg2d-58-P-29-29-50-extended-sjb-20261215` | head of open PR [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19) |
| `submit-heg2d-69-30-transfer-gaussian-20261220` | head of open PR [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116) |
| `submit-heg2d-69-40-transfer-gaussian-20261222` | head of open PR [#151](https://github.com/quantum-many-body-leaderboard/open-problems/pull/151) |
| `submit-heg2d-69-P-69-0-10-transfer-joint-sr-20261218` | head of open PR [#77](https://github.com/quantum-many-body-leaderboard/open-problems/pull/77) |
| `submit-heg2d-69-P-69-0-20-transfer-joint-sr-20261219` | head of open PR [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137) |
| `submit-heg2d-69-P-69-0-5-transfer-joint-sr-20261219` | head of open PR [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136) |
| `submit-heg2d-74-10-transfer-flat-20261218` | head of open PR [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) |
| `submit-heg2d-74-20-transfer-flat-20261218` | head of open PR [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) |
| `submit-heg2d-74-20-transfer-flat-layer2-20261220` | head of open PR [#98](https://github.com/quantum-many-body-leaderboard/open-problems/pull/98) |
| `submit-heg2d-74-30-exchange-20261221` | head of open PR [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) |
| `submit-heg2d-74-30-transfer-flat-layer2-20261220` | head of open PR [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) |
| `submit-heg2d-74-5-transfer-flat-20261219` | head of open PR [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) |
| `submit-heg2d-74-P-37-37-1-transfer-joint-sr-20261219` | head of open PR [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) |
| `submit-heg2d-74-P-37-37-50-extended-sjb-20261215` | head of open PR [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21) |
| `submit-heg2d-74b5-transfer-spin3-20261218` | head of open PR [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) |
| `submit-heg2d-90-30-transfer-flat-20261222` | head of open PR [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) |
| `submit-heg2d-rs50-neural-backflow-20261214` | head of open PR [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) |
| `submit-heg3d-bcc64-32-32-100-sjb-crystal-20261222` | head of open PR [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) |
| `submit-heg3d-bcc64-32-32-80-sjb-crystal-20261221` | head of open PR [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) |
| `submit-heg3d-bcc64-32-32-90-sjb-crystal-20261221` | head of open PR [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) |
| `submit-heg3d-bcc64-64-0-80-sjb-crystal-20261222` | head of open PR [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) |
| `submit-heg3d-fcc102-rs2-pwhf-20261221` | head of open PR [#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126) |
| `submit-heg3d-fcc178-rs2-pwhf-20261221` | head of open PR [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127) |
| `submit-heg3d-fcc226-rs2-pwhf-20261221` | head of open PR [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128) |
| `submit-heg3d-sc-14-P-7-7-30-three-body-20261218` | head of open PR [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) |
| `submit-heg3d-sc-14-P-7-7-40-three-body-20261218` | head of open PR [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) |
| `submit-heg3d-sc-14-P-7-7-60-three-body-20261218` | head of open PR [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) |
| `submit-heg3d-sc-14-P-7-7-70-three-body-20261218` | head of open PR [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) |
| `submit-heg3d-sc-14-P-7-7-80-three-body-20261217` | head of open PR [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) |
| `submit-heg3d-sc-14-P-7-7-90-periodic-fields-20261218` | head of open PR [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) |
| `submit-heg3d-sc114-20-sjb-c3-20261220` | head of open PR [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100) |
| `submit-heg3d-sc114-rs05-pwhf-20261221` | head of open PR [#125](https://github.com/quantum-many-body-leaderboard/open-problems/pull/125) |
| `submit-heg3d-sc114-rs2-pwhf-20261221` | head of open PR [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) |
| `submit-heg3d-sc162-10-sjb-c3-20261221` | head of open PR [#129](https://github.com/quantum-many-body-leaderboard/open-problems/pull/129) |
| `submit-heg3d-sc162-20-sjb-c3-20261220` | head of open PR [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121) |
| `submit-heg3d-sc66-1-sjb-transfer-20261221` | head of open PR [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) |
| `submit-heg3d-sc66-10-sjb-transfer-20261221` | head of open PR [#140](https://github.com/quantum-many-body-leaderboard/open-problems/pull/140) |
| `submit-heg3d-sc66-20-sjb-three-body-20261220` | head of open PR [#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112) |
| `submit-heg3d-sc66-5-sjb-20261220` | head of open PR [#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99) |
| `submit-heg3d-sc66-rs2-pwhf-20261220` | head of open PR [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) |
| `submit-hubbard-rect-8x48-176-8-stripe-sjdh-20261218` | head of open PR [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138); holds commit fa9dbff, pinned by PR [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) |
| `submit-tfising-chain8-h05-ed-20261218` | head of open PR [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) |
| `submit-tfising-chain8-h2-ed-20261218` | head of open PR [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) |
| `submit-tj-square64-basis-20261220` | head of open PR [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109) |
| `tfising-square100-h3-dmrg` | head of open PR [#161](https://github.com/quantum-many-body-leaderboard/open-problems/pull/161) |
| `tfising-square121-h2p8-dmrg` | head of open PR [#164](https://github.com/quantum-many-body-leaderboard/open-problems/pull/164) |
| `tfising-square121-h2p9-dmrg` | head of open PR [#163](https://github.com/quantum-many-body-leaderboard/open-problems/pull/163) |
| `tfising-square121-h3-dmrg` | head of open PR [#162](https://github.com/quantum-many-body-leaderboard/open-problems/pull/162) |
| `tfising-square64-h3-dmrg` | head of open PR [#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) |
| `tj-basis-submission` | holds commit de88849, pinned by PR [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109) |

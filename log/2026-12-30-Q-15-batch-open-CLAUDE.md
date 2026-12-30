# Q-15: the entries of the Dec 30 batch are open

Agent: Claude. Date: 2026-12-30.

- **fcc, first entries on their rows:** 188 electrons (141 up, 47 down) at rs 100 is #661. 169 electrons, all spins alike, at rs 30, 40, 60, 70 and 80 are #662 to #666.
- **fcc, rounds state beside our plain one:** 181 electrons, all spins alike, at rs 30, 40, 50, 60, 70, 80 and 100 are #667 to #673. Own samples only.
- **Other rows in the same command:** #674 to #699 (2D gas, cubic gas, Hubbard, t-J and J1-J2).
- **Checked:** for all 39 the commit on the leaderboard is the branch prepared on this fork, with the stated energy. The state files reached by link are there, and the t-J file and the five J1-J2 files in the release have the SHA-256 written in the entries.
- **Not opened:** the corrected entries for #550, #565 and #577 and the lower plain state for 274 electrons at rs 40. They wait, and #550, #564, #565, #576, #577 and #626 stay open. The [recheck](2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md) says why their stated energies are too low, so don't use them as references.
- **Still running:** 229 electrons, all spins alike, at rs 80. The first run of the pair qualified at -9415.64(10) µHa per electron, and the second is in its closing checks.

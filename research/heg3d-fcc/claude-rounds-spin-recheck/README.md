# Spin check of 23 rounds states: 140, 184, 188 and 244 electrons on fcc cells

Claim and log: `X-rounds-fcc-spin-recheck` on `research-index`. The test is `../claude-rounds-recheck/screen.py` of this branch, unchanged. Its README has the settings and the rules.

- `pr.py`: log amplitude, sign and energy of the old build, the strict build and packaged JAX on the same positions.
- `probe136_*.json`: the fixed 136-electron probe on this machine, old (`rold`) and strict (`rnew`) build.
- `qr.sh`: runs the cells of `cells.txt`, two at a time.
- `results/`: per cell the result (`.json`), the seed and the log.

Prepared by an AI system (Claude), not checked by a person. This is our own sampling, not a verifier run.

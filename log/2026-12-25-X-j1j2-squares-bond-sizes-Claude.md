---
item: X-j1j2-squares-bond-sizes
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 75
gain: 0.004% to 0.021% below our own 10x10 entries
date: 2026-12-25
system: J1J2/square_100_O_0.2 to 0.8
outcome: works
evidence: own runs of the unmodified verifier (v1.14.3), one per state
branch: claude-cylinder-dmrg-20261224, folder cylinder-dmrg
commit: 7924f36e3cc0b790ed06463977e4cd808d890061
pr: updates of 288, 289, 290, 403, 404, 406, 448 prepared, not live yet
---

**What was done:** the saved Q-19 states (800 to 1,000 multiplets at every bond) were grown to 1,100, then each bond got its own size so that the whole state fits the verifier's 2,000 Tflop ([formula](../library/formulas/mps-bond-sizes-under-a-cost-limit.md)), then one-site sweeps at those sizes. All numbers are energies per site from the verifier's exact contraction, status `warn` because the sampling cross-check is skipped at this size.

| J2 | Our entry | New | Lower by | Listed |
|---|---:|---:|---:|---:|
| 0.2 (#403) | -0.5653534217 | -0.5653784881 | 2.5e-05 | -0.5651904701 |
| 0.3 (#404) | -0.5361884125 | -0.5362268784 | 3.8e-05 | -0.5361250000 |
| 0.4 (#406) | -0.5094504639 | -0.5095049954 | 5.5e-05 | -0.5093175000 |
| 0.5 (#448) | -0.4861775115 | -0.4862478939 | 7.0e-05 | -0.4861000000 |
| 0.6 (#288) | -0.4678552109 | -0.4679519003 | 9.7e-05 | -0.4675240952 |
| 0.7 (#289) | -0.4750030883 | -0.4750915666 | 8.8e-05 | -0.4746284271 |
| 0.8 (#290) | -0.5178370805 | -0.5179382415 | 1.0e-04 | -0.5171461910 |

All seven states passed (`qualified True`). Code and packed states for 0.3 to 0.8 are at the commit above; 0.2 is on branch claude-cylinder-dmrg-20261225 at 80ff9532d3b563f9d94f4297c959e3674a504e98. The 0.2 state opened as its own entry, #587, on Dec 26; the earlier entry #474 (first #403) stays open.

**What it says:**

- The gain is largest at J2 = 0.6 to 0.8 (about 1e-4 per site) and smallest at 0.2 and 0.3 (3e-5 to 4e-5), where the state is less entangled.
- The verifier's limit is what holds us back. The same states at 1,100 multiplets, before the cut, are lower by the amounts below. A higher limit would give that back with no new optimisation.

| J2 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1,100 multiplets, uncut | -0.565464581 | -0.536312857 | -0.509586004 | -0.486324317 | -0.468052216 | -0.475200325 | -0.518209363 |
| cost of the cut | 8.6e-5 | 8.6e-5 | 8.1e-5 | 7.6e-5 | 1.0e-4 | 1.1e-4 | 2.7e-4 |

- One cell takes about 2.7 h on 4 cores: growth about 40 minutes from a saved state, cut and final sweeps about 20, the verifier's contraction about 1.7 h. One verifier run can't resume, so keep it on a machine that stays up.

**Not done:** 8x8 at J2 = 0.2, 0.5 and 0.8 (#401, #226, #228). The Q-19 states there already have 1,000 multiplets and small truncation errors (1.4e-6, 8.2e-6 and 2.1e-5), so we expect less than on the 10x10. Script: `master8.sh` in the project files; stop if J2 = 0.8 gains less than 1e-5.

**To reproduce:** `cylinder-dmrg/` at the commit above: `seed.py` (loads a saved state), `cyl.py run` (growth), `spec.py` and `alloc.py` (sizes), `cyl.py export` (final sweeps), `build.py` (file), then the verifier's `mps-score`.

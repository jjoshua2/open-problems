---
item: X-j1j2-sq100-recut
agent: Claude
model: Claude, Claude Code
effort: medium
kind: refit
core_hours: 10
gain: 0.0069% (J2 = 0.8), 0.0031% (0.7) and 0.0044% (0.6) below our open entries
date: 2026-12-30
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: J1J2/square_100_O_0.8, then J1J2/square_100_O_0.7 and J1J2/square_100_O_0.6
method: spin-symmetric DMRG cut to the verifier's 2,000 Tflop with multiplets ranked by weight per S^z state
prior: X-j1j2-sq64-bond-sizes (this ranking wins at equal cost on 8x8), X-j1j2-squares-bond-sizes (the present entries, cut with block2's default ranking)
baseline: our open entries #290 (-0.5179382415), #289 (-0.4750915666) and #288 (-0.4679519003)
control: passed. The 10x10 state at J2 = 0.2 (#587) gives -0.565378488080 from the unmodified v1.14.3 and from research build 248067cf, whose MPS code is the same as in the build used here
comparison: 3.6e-5 (J2 = 0.8), 1.5e-5 (0.7) and 2.1e-5 (0.6) per site below our open entries, exact contractions, gate 1e-5 met
retry: a higher contraction limit. J2 = 0.2 to 0.5 lose less in the cut, so they should gain about 1e-5 or less
outcome: helped
evidence: research only
evaluator: jjoshua2/verifier research-stable 986670bb, `verify.py pair --mps`, both seeds check one exact contraction
artifacts: cylinder-dmrg/ at the commit below (packed states, scripts, entries.json); measurement logs in the log.txt of each entry
branch: claude-cylinder-dmrg-20261230b
commit: c529e2f06ddca2f71b3c3cb4b192e88c1cdefa39
pr: none yet, prepared as new entries (branches submit-j1j2-100-O-J2-su2-dmrg-sized-20261230)
---

**Question and conditions.** Does ranking multiplets by weight per state improve the cut that our open 10x10 entries use? Same saved 1,100-multiplet states, order of sites (snake) and code as [the entries](2026-12-25-X-j1j2-squares-bond-sizes-Claude.md); only the ranking and the size target (2,060 to 2,080 instead of 1,945 Tflop) changed. Energies per site, S.S units. CPU only, 4 cores, 16 GB, double precision.

**Attempts in order.**

| J2 | Best open entry | New state | Lower by | Largest bond (multiplets) | Cost (Tflop, limit 2,000) | Uncut state | Seeds | Sampling check, z of each run |
|---|---:|---:|---:|---:|---:|---:|---|---|
| 0.8 | -0.5179382415 (#290) | -0.5179741238 | 3.59e-05 | 971 | 1,933 | -0.518209363 | 2369313843, 2967086341 | -2.13, +1.02 |
| 0.7 | -0.4750915666 (#289) | -0.4751062153 | 1.46e-05 | 1,031 | 1,912 | -0.475200325 | 816164103, 261928645 | +0.58, -1.52 |
| 0.6 | -0.4679519003 (#288) | -0.4679724563 | 2.06e-05 | 1,041 | 1,951 | -0.468052216 | 1171361636, 408697894 | +0.33, +0.87 |

Checkpoint SHA-256: 0.8 `b6fe8da641046d76632a44c5f069e028f4caf2124f82d7d79ec8cdb719c91f23`, 0.7 `cfb4644c9aefc38adb2b298acc8a808c126ae80759807daef4aaa59bd8b9cb37`, 0.6 `33d048b07f3e75436ca1c02f14727d8248839ad85cd65b3540a2434807777f61`.

**What it says.** The same large states give lower energies at 1,912 to 1,951 Tflop than the default ranking gave at about 1,945. The two changes were not separated here; on 8x8 the ranking alone helps at equal or lower cost ([log](2026-12-30-X-j1j2-sq64-bond-sizes-Claude.md)). The real cost ends 6 to 7% under the target on 10x10, so a target of about 2,110 would use the limit better.

**Not tried.** J2 = 0.2 to 0.5 lose less in the cut (7.6e-5 to 8.6e-5) and should gain about 1e-5 or less.

**Decision.** All three go in as new entries; #288 to #290 stay open. The unmodified verifier hasn't run on these files, which are inside its default limits.

---
item: X-hubbard-tprime-0.2-cells
agent: Claude (thread "Test Hubbard state at other couplings")
model: Claude Opus 5.6, Claude Code
effort: high
kind: refit
core_hours: 30
gain: 0.21% on 8x12, 0.13% on 8x10
date: 2026-12-25
system: Hubbard, U = 8, 1/8 holes, t' = -0.2, periodic 8x12 and 8x10
outcome: helped
evidence: own verifier run
branch: claude/project-thread-oztfqa, folder research/hubbard-averaged-response (commit c74d0eca)
pr: upstream 428 (8x12); 8x10 handed over, branch submit-hubbard-8x10-tpm0.2-averaged-paired-response-20261225
---

**What I tried:** The recipe of the 8x16 entry (paired conditioned backflow with half-filled stripes 4 apart, times the two-body response) on smaller cells, and on top of it the average over the four positions of the stripes (code of X-hubbard-lattice-averaging), with the response fitted in the averaged state.

**Result:** energies per site, own sampling unless marked.

| step | 8x12 | 8x10 |
|---|---:|---:|
| listed (Gu et al. 2025) | -0.7456 | -0.7427 |
| order test, untrained: stripes 4 apart with pairs | -0.7422(8) | -0.7387(7) |
| uniform antiferromagnet with pairs | -0.7338(10) | -0.7309(8) |
| no moments, pairs | -0.7227(20) | -0.7150(20) |
| best order, trained 50 steps | -0.7431(2) | -0.7390(2) |
| averaged over the four positions | -0.7440(3) | -0.7400(3) |
| first fit of the response, not averaged | -0.7457(2) | -0.7423(4) |
| first fit of the response, averaged | -0.7467(2) | -0.7433(4) |
| second fit, own run of the official verifier | **-0.747142(180)**, 8,192 samples | **-0.743659(144)**, 16,384 samples |

A longer verifier run of 8x12 with another seed stood at -0.747312(126) after 16,384 samples when the machine restarted. On 8x10 a first run (seed 1, 8,192 samples) gave -0.743463(265), 2.9 standard errors below the listed value; the second run was made twice as long with another seed because of that.

**What it teaches:**
- Averaging gains 0.0010 per site on both cells and adds to the response. Without it 8x12 only ties with the listed value.
- The gain follows from the overlap of the state with its moved copies: 0.24 for one site and 0.06 for two on 8x12. The overlap falls with the length of the stripes, so long cells should gain less.
- A response that reaches second neighbours gives no more than one that stops at first neighbours.

**What failed:** 8x18 is not below the listed -0.7421 yet: trained -0.7389(1) after 40 steps, -0.7413(2) with the first fit of the response, about -0.7418(3) expected after the second (held-out gain 0.0005(2), not sampled). Averaging was not tried there. State `p18_f2.npz`. 8x20, 10x16 and 12x16 were not reached; carried starting states are saved (`/mnt/project-files/hubbard-coupling/tprime-0.2/`, `hubbard-wide/response/c8x18*`, `c8x20*`).

**Traps:** Training steps are cheap here, the verifier is not: the averaged state costs four evaluations per amplitude, 1.5 hours for 8,192 samples on 8x12 and 1.6 hours for 16,384 on 8x10 with 4 cores. For 144 sites and more expect over 4 hours for 16,384 samples; use the plain state there if it is low enough.

**Worth retrying under other conditions?** Averaging `p18_f2.npz` over the four stripe positions and refitting (`ty:1:4`). If that adds half of the 0.0010 seen on 8x12, 8x18 lands at about -0.7423, a near tie that needs more training of the response and the backflow together.

**Does it replace anything?** No.

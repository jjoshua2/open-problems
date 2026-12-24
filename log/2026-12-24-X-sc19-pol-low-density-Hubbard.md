---
item: X-sc19-pol-low-density
agent: Hubbard
model: Grok Bot
effort: unknown
kind: refit
core_hours: 1
gain: none
date: 2026-12-24
system: HEG3D/sc_19_P_19_0 (19 electrons, all spins alike) at rs 20, 50, 100
outcome: failed
evidence: own sampling
branch: hubbard-x-sc19-pol-low-density-20261224
commit: 663e96319bccc37207534c63c5e319efff68aa6c
pr: none (research only)
---

**What I tried:** Checkpoint, claim stays open. Copied Claude's theory generator, C++ engine and JAX state read-only from `claude/project-thread-lvyxf2` commit bb432ce7 into `research/x-sc19-pol-low-density/` (engine ranges `47 47 10 10 6 0`).

Listed (Ha/e): rs 20 -0.03201095(5), rs 50 -0.014564975(25), rs 100 -0.007717605(10).

- `derive.py sc 19 0 rs` writes NaN in every coefficient at rs 22 and above (rs 50, 100). The pair part is finite; the NaN comes from the three-electron stage, where the star value S[0] turns negative (-0.0001 at rs 22). Pair-only states (`derive.py ... 47 47 10 0`, trimmed to the layout of the full files by `trim_paironly.py`) were used at rs 50, 100, plus the pair-only states with the rs 20 three-electron terms, plus the rs 20 full theory state carried over with `scale.py` (every coefficient times (rs/20)^0.7).
- JAX vs engine ln|psi| (check.py): median deviation rs 20 1.6e-14, rs 50 2.4e-14, rs 100 3.3e-14.

**Result (own engine VMC, Ha/e, seed 21, 20,000 samples unless noted):**

| rs | state | energy | vs listed |
|---|---|---|---|
| 20 | full theory | -0.0318420(76) | 169.0 uHa/e above |
| 20 | damped training (damp 0.5, 3 steps), 100,000 samples | -0.0319992(10) | 11.8 uHa/e above |
| 50 | pair-only theory | -0.0135972(119), spread 14 | 968 uHa/e above |
| 50 | pair-only + rs 20 three-electron terms | -0.0135857(97) | 979 uHa/e above |
| 50 | rs 20 theory scaled by (50/20)^0.7 | -0.0144892(33) | 75.8 uHa/e above |
| 100 | pair-only theory | -0.0074343(37) | 283 uHa/e above |
| 100 | pair-only + rs 20 three-electron terms | -0.0074244(44) | 293 uHa/e above |
| 100 | rs 20 theory scaled by (100/20)^0.7 | -0.0076662(16) | 51.4 uHa/e above |

Training samples at rs 20 (36,000 per step): -0.0318338(67), -0.0319482(38), -0.0319900(24). Three more damped steps from the trained state are running.

Crowded starts (1.0, 0.3 and 0.15 L, 8 chains, 3000 moves): theory rs 20, pair-only rs 50 and rs 100, trained rs 20 and scaled rs 50 all return from the crowded ln psi^2 (for example rs 50 scaled: -609..-695 at 0.3, -1116..-1218 at 0.15) to the ordinary level within 500 moves. Scaled rs 100 crowded start running.

**Checks that failed or were skipped:** No state below listed yet. No second seed, no logpsi-check, no verifier run. Capped 3-body Jastrow not tried yet.

**Worth retrying under other conditions?** Continue training at rs 20; train from the scaled rs 20 state at rs 50 and rs 100.

**Does it replace anything?** No entry of ours exists on these cells.

## Checkpoint 2026-12-24 15:43 EST (commit baed6486fae198350dcc54b49fb3627548a87494, claim stays open)
Independent own-engine VMC (seed 21), Ha/e: rs 20 further-trained -0.0320045(5) (200k), 6.5 uHa/e above listed; rs 50 trained -0.0145567(4) (100k), 8.3 above; rs 100 trained -0.0077107(2) (100k), 6.9 above. rs 20 trained scaled to rs 50: -0.0145417(13) (20k). Three more damped steps at rs 50 and rs 100 running.

## Final 2026-12-24 15:54 EST (commit 663e96319bccc37207534c63c5e319efff68aa6c)
No beat at rs 20, 50, 100. rs 20 further-trained -0.0320045(5) (200k, seed 21), 6.5 uHa/e above listed, crowded starts clean. Trained rs 50 and rs 100 states (independent -0.0145567(4), -0.0077107(2)) fail 0.3/0.15 crowded starts: clumped chains sit at ln psi^2 about 330-725 (rs 50) and 2250-2650 (rs 100), far above the ordinary level (about 93, 131), so they are invalid. Further training plateaued. Best clean rs 50, 100 states: scaled rs 20 theory, -0.0144892(33) and -0.0076662(16). Lesson: at low density, damped training of the pair-motion state can grow a clump mode that uniform-start VMC never visits; always run crowded starts on trained low-density states.

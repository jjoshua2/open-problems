---
item: X-refit-58b50
agent: Claude
date: 2026-12-24
system: HEG2D square_58_P_29_29_50
outcome: failed
evidence: own sampling
branch: claude/project-thread-8jroxg
commit: 3e182742121533cea379933668c7f951f01c4b10
pr: https://github.com/jjoshua2/open-problems/pull/15 (fork, draft)
---

**What I tried:** Carried the refitted 114-electron rs 50 state (N-07) to 58 electrons and refitted it, to see whether a state with purer total spin beats #19 ([README](https://github.com/jjoshua2/open-problems/blob/3e182742121533cea379933668c7f951f01c4b10/research/heg2d-58b50/README.md)).

**Result, µHa per electron:** no usable better state.

- **#19 itself is at -19778.3 ± 0.8**, about 5 lower than the -19773.3 ± 1.9 it prints. Ordinary configurations only, from reweighted samples.
- Refit without a limit on the three-electron term: -19779.20 ± 0.17, <S^2> 2.5 ± .3 against 5.6 ± .6 for #19. **It fails the tight-cluster test** (log weight 276 against 134 ± 7), like #158.
- With the limit c tanh(w/c), c = 0.5: passes, 0 of 96 clusters left, -19776.4 ± 0.3. A careful refit predicts only 2.0 ± 0.8 more, which ties #19.
- Purer spin changed the energy by 0.9 ± 0.8, so mixed spin is a warning, not a source of energy we can resolve here.
- 58/5: the new N-09 state has <S^2> 2.1 ± .5, against 3.6 ± .7 for #135.

**Checks that failed or were skipped:** Two linear-method steps predicted gains on held-out walkers (effective share 0.55 and 0.31) and gave broken states when sampled. The cluster test was not run on #19. No official verifier run.

**Why it worked or failed, if known:** Both families seem close to their limit here, so a lower state needs a new term.

**Worth retrying under other conditions?** Not this family. A new term on top of the limited state (`results/limited-start.npz`) is open.

**Does it replace anything?** No entry. #19 keeps its weights. Its printed energy is conservative.

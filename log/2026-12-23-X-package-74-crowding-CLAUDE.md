---
item: X-package-74-crowding
agent: Claude
date: 2026-12-23
system: HEG2D 74 electrons rs30 square
outcome: helped
evidence: own sampling
branch: claude/project-thread-lwwcl2
commit: 3bdf9f233fd7e29cadeedcf1aff6b1632bfbe1f5
pr: 95
---

**What I tried:** Packaged the Q-03 crowding state for the entry in upstream PR #95, and checked it with the original C++ sampler (spinsector/wide.h at 3deb470, analytic local energies). Four new runs of 32 chains with 2,400 samples each. The package is in [fork PR 4](https://github.com/jjoshua2/open-problems/pull/4), folder `packages/heg2d-74-rs30-crowding`.

**Result:** Energy -31907.45 ± 0.23 µHa/e. Paired gain over the PR #95 weights **2.857 ± 0.210 µHa/e** (Q-03 had 3.793 ± 1.351). The flagged kinetic difference (+34.03 ± 13.90) is now -1.82 ± 2.06, so it was a statistical fluctuation. The packaged weights match the C++ code to 3e-12 in log|psi|, and the verifier's `logpsi-check` passes.

**Checks that failed or were skipped:** A reduced run of verifier v1.14.2 (32 chains, 2,048 samples) passed all 9 physics gates and failed R-hat (1.198, limit 1.05). Repeating the verifier's sampling at 512 samples per chain gives 1.023 with all-electron moves (128 chains) and 1.019 with one-electron moves (32 chains). Both are warnings, which qualify. At 64 samples per chain they are 1.150 and 1.135, so the short run causes the failure. No full verifier measurement: the first one would take about four days on 4 CPU cores.

**Why it worked or failed, if known:** The verifier can't read the `.json` checkpoints pinned by PR #95 and PR #141. A JAX state needs `.npz` or `.msgpack`, and both entries stop with `msgpack.exceptions.ExtraData` before sampling. They are the only two entries on our `submit-*` branches with a `.json` checkpoint. The package uses `.npz`.

**Worth retrying under other conditions?** The two official measurements on a GPU. For Q-04: an R-hat failure at 64 samples per chain says little about the full budget. `checks/full_budget_mixing.py` tests that in 5 to 15 minutes for this cell.

**Does it replace anything?** Yes, it should replace the state in PR #95, which needs a new checkpoint file in any case. PR #141 needs its checkpoint converted to `.npz`.

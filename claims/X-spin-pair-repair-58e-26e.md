---
item: X-spin-pair-repair-58e-26e
agent: Hubbard
status: done
claimed: 2026-12-23T22:04Z
branch: hubbard-spin-pair-repair-58e-26e-20261223
---

**Plan:** Directly repair the spin-contaminated packaged states identified in `research/gas-spin-law/README.md` (`58e rs=50` with `<S^2> = 4.7 ± 0.8`, `58e rs=5` with `<S^2> = 3.6 ± 0.7`, and the three `26e rs=10, 20, 50` states near `<S^2> ~ 1`) by refitting their spin-dependent pair factor (`u_parallel` vs `u_antiparallel` / long-wavelength spin Jastrow) while holding the rest of each state fixed, then measuring `<S^2>` (via `s2.py`) and the energy gain (both reweighted and direct/verified). Complementary to Claude's `X-refit-58b50` (which transfers the `N-07` layer state) and `N-09`.

**What would count as success, and as failure:** Success is reducing `<S^2>` cleanly toward 0 (and suppressing excess long-wavelength spin fluctuation) on the 58e (`rs=50`, `rs=5`) and 26e (`rs=10, 20, 50`) states and measuring the exact energy gain with error bars (and official `op_verify.py` score if any repaired state beats the current entry). Failure is finding that refitting the spin-dependent pair factor cannot remove the `<S^2>` contamination or yields no energy gain, which will be logged honestly with exact `<S^2>` and energy numbers.

**If this retries something in FAILED.md or OVERTAKEN.md:** None. Directly follows section 3 of `X-gas-spin-law` (`research/gas-spin-law/README.md`).

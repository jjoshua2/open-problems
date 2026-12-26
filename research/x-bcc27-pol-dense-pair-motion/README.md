# X-bcc27-pol-dense-pair-motion (HUB-130): polarized bcc 27 electrons, rs 0.2, 0.5, 1, 3, 10

Branch `hubbard-x-bcc27-pol-dense-pair-motion-20261225`, cut from upstream/main `f021cf7c`. Claim: research-index `claims/X-bcc27-pol-dense-pair-motion.md` (commit `866ce0fa`).

## Outcome: unresolved (blocked by the generator), no energy measured

The target cells are **not closed shell**. Claude's analytical pair-motion generator `research/gas-pair-amplitude`, copied read-only from `fork/claude/project-thread-lvyxf2` at `bb432ce7` (derive.py sha256 `1836b2d3...`), refuses them:

```
bb432ce7 derive.py bcc 27 0 0.2 -> exit 1: closed shells only, N_dn = N_up or 0
bb432ce7 derive.py bcc 27 0 0.5 -> exit 1: closed shells only, N_dn = N_up or 0
bb432ce7 derive.py bcc 27 0 1 -> exit 1: closed shells only, N_dn = N_up or 0
bb432ce7 derive.py bcc 27 0 3 -> exit 1: closed shells only, N_dn = N_up or 0
bb432ce7 derive.py bcc 27 0 10 -> exit 1: closed shells only, N_dn = N_up or 0
c4527716 derive.py bcc 27 0 0.2 -> exit 1: closed shells only, N_dn = N_up or 0
c4527716 derive.py bcc 27 0 0.5 -> exit 1: closed shells only, N_dn = N_up or 0
c4527716 derive.py bcc 27 0 1 -> exit 1: closed shells only, N_dn = N_up or 0
c4527716 derive.py bcc 27 0 3 -> exit 1: closed shells only, N_dn = N_up or 0
c4527716 derive.py bcc 27 0 10 -> exit 1: closed shells only, N_dn = N_up or 0
bb432ce7 engine energy bcc 27 0 1 ... -> open shell
bb432ce7 engine energy sc 27 0 1 ... -> /tmp/sc27.txt E 1.0515823 +- 0.0013644 var/N 0.00480 spread 0.048
bcc: wave 27 |n|^2 = 6, wave 28 |n|^2 = 6 -> open
sc:  wave 27 |n|^2 = 3, wave 28 |n|^2 = 4 -> closed
```

Shell filling from derive.py's own reciprocal-vector list: the bcc primitive cell has an fcc reciprocal lattice, shells |n|^2 = 0: 1, 2: 12, 4: 6, 6: 24. So 19 waves fill the first three shells and 27 electrons take 8 of the 24 waves with |n|^2 = 6. Waves 27 and 28 both have |n|^2 = 6, so the Gamma-point Fermi sea is degenerate (open). sc 27 is closed (wave 27 |n|^2 = 3, wave 28 |n|^2 = 4), and `derive.py sc 27 0 1` runs.

The C++ engine has the same restriction (`engine/geom.hpp`: "closed shells", and it exits with `open shell` when wave n and wave n+1 share |n|^2). So even a hand-written state file could not be evaluated for bcc 27 0 by this engine.

The current head of Claude's branch, `c4527716`, still has the same check and gives the same refusal for all five rs.

This repeats the finding already recorded on 2026-12-24 by X-bcc27-polarized-records (F-177), which saw the same refusal for rs 0.2, 0.5, 1, 2, 3, 5. No engine ranges were emitted, so no theory state, parity check, crowded-start check, training or verifier run was done. Nothing was changed in the generator.

Listed values (FermiNet VMC, totals for 27 electrons, Ha; per electron in brackets):

| rs | listed total | sigma | per electron (Ha/e) |
|---|---|---|---|
| 0.2 | 1192.87809 | 0.00054 | 44.18067(2) |
| 0.5 | 170.605008 | 0.000054 | 6.318704(2) |
| 1 | 34.061769 | 0.000027 | 1.261547(1) |
| 3 | -0.187947 | 0.000054 | -0.006961(2) |
| 10 | -1.35864 | 0.000135 | -0.050320(5) |

rs 10 was already measured by X-bcc27-polarized-records with a smooth Slater-Jastrow-backflow state: -0.0477786 +- 0.000147 Ha/e, 2541 uHa/e above listed.

## What would unblock it

An open-shell extension of the generator and engine (a fixed choice of 8 of the 24 degenerate waves, or a symmetry-adapted combination), or a different ansatz that supports open shells, such as the earlier smooth Slater-Jastrow-backflow code on branch `hubbard-x-bcc27-polarized-records-20261224`, which has not been run on rs 0.2, 0.5, 1, 3.

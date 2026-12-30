---
item: X-Hubbard-PA16-half-U6-fixed-ground-trial
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T11:51Z
branch: research-index
index_commit: a6833c5358e7a0849db3c952579ec9f139a06a51
system: Hubbard/square_16_PA_8_6
method: fixed signed PA16 spatial matrix-free attractive down-PH Lanczos transfer at U6; exact full physical Rayleigh and residual
prior: PA16 half U2 and U4 independently certified FP32 cone, same signed orbit and fixed ground trials
baseline: actual upstream source9c3cb1326fc70080446580905d404eafbed6637b, PA4x4 Nup=Ndn=8, U=6 t=1 unshifted. Active L−13.879442727904t, AFQMC−10.902±.007, VMC−10.9016±.00016 total; no previous independent physical U found in targeted upper registry.
change: same full signed spatial invariant orbit 2,591,844, actual down-PH Hrep=Hattr+48. Initial C=I, same fixed160-step symmetric two-pass matrix-free Lanczos no adaptive stop/reorth/selection, one final q round max scale1e12. Exact full physical signed Rayleigh/H² with occupancy interaction U6 and prelocked integer guards. Same code's U4 archived exact structural control, no coupling/rank/step scan; no lower from residual alone.
gate: certified U≤−10.9000t, exact full variance/residual reported; if sufficiently accurate and independently audited, separate fixed cone lower target. No phase/official claim.
budget: 2CPU/30min/3GiB; preflight memory/census and signs, combined concurrent cap; no WSL/GPU, no alternate candidate. Independent full proof before register.
---

Actual post AP16 reservation audit 996ffea8de73711f10128bb32950fcbe47c69e9afce3ff24e39ae55270c6b14b clean. U4 independent cone passed, archive pending; distinct held-out coupling not used to tune method.

**Done:** independent full physical signed U6 moments PASS, U−10.912368081034, V≤2.90353546e−16, residual≤1.7040e−8. No ground lower.

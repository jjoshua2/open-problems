---
item: X-Holstein-AP8-Temple-centered-M16-trial
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T10:38Z
branch: research-index
index_commit: e8ce0e006aae227a9526897607e63a657cfa6e03
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed centered rank16 D8 invariant warm sparse Lanczos using frozen M14 q, exact integer Rayleigh and full H² including rank17 exterior, inherited independently certified beta -11.10
prior: X-Holstein-AP8-Temple-centered-M14-trial, independently exact M14 gap width .000051531676t
baseline: actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, frozen M14 proof e8ce0e006aae227a9526897607e63a657cfa6e03 q SHA a46e9d2ca61690ae590155247d3e8d884e9d163e2dbac0678e9dfa0fa9b08d71, E0 [-11.388447703035,-11.388396171360], Esep fixed
change: warm transfer sole frozen integer q14 into one M16 fixed 120-step sparse symmetric orthonormal-coordinate Lanczos, fixed two-pass recurrence, no reorthogonalization or early stopping/step selection; normalize and round once at 1e12 scale ties away zero; exact full H² including all rank17 exterior
gate: independent exact class-gap width <= .00001t (user original five-decimal gate); stretch <= .0000001t, user FP32-level goal; preserve weaker intermediate, no rank scan or pole tuning
budget: 2 CPU cores, 30 minutes, 4GiB RSS; preflight census and peak memory, no WSL/GPU, stop if resource limit or arithmetic blocker. Independent exact audit before register; no external solution posting without specific user approval.
---

M14 closed with exact independent validation at e8ce0e00. Correct claim status to done in same new commit; prior actual audit af6a6006d7231b38042e777a7809cc9c492088c01913f317b5c8e320b3054226 flagged only status spelling, otherwise new log OK. No blind overlap. Fixed new M16 only. 

**Done:** independent full literal rank17 moments match. Gap width .000002983654t fulfills five-decimal gate; 1e-7 stretch nonwin. New M18 separate reservation.

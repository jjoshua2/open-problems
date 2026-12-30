---
item: X-Holstein-AP8-Temple-centered-M18-trial
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T10:43Z
branch: research-index
index_commit: 96ebc2bc8e4298ddc13dab3b83bf2559e05713ae
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed centered rank18 D8 invariant warm sparse Lanczos using frozen M16 q, exact integer Rayleigh and full H² including rank19 exterior, inherited independently certified beta -11.10
prior: X-Holstein-AP8-Temple-centered-M16-trial independently exact class gap width .000002983654t
baseline: actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, frozen M16 proof 96ebc2bc8e4298ddc13dab3b83bf2559e05713ae q SHA 3b8ac26bc007f7a30eca44c5a1875e439f320d226f44d69dbc674b3ccba312e2, E0 [-11.388400250125,-11.388397266472], Esep fixed
change: warm transfer frozen q16 into one M18 fixed 120-step sparse symmetric orthonormal-coordinate Lanczos, fixed two-pass recurrence, no reorthogonalization or early stopping/step selection; normalize and round once at 1e12 scale ties away zero; exact full H² including all rank19 exterior. Preflight memory and exact weight/coordinate overflow.
gate: independent exact class-gap width <= .0000001t user explicit FP32 goal, intermediate material width reduction at least 50 percent; preserve five-decimal proof; no other rank or pole tuning.
budget: 2 CPU cores, 30 minutes, 4 GiB RSS; preflight full census and memory, no WSL/GPU, stop on resource/arithmetic blocker. Independent exact audit before registration; hold ALL external submissions until FP32 target and user-specific approval as required.
---

M16 done archive 96ebc2bc; actual startup and audit 4df68581ec55a51afc8ed7a5ecaea17eddd276200c324344beb01395817878cb clean. No blind overlap. User wants FP32 before submit; M18 only.

**Done:** exact full rank19 independent audit matches all60 moments. Width 1.40360e-7, intermediate PASS, FP32 stretch NONWIN; new residual attempt separate claim.

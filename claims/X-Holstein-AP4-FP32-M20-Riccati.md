---
item: X-Holstein-AP4-FP32-M20-Riccati
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T10:45Z
branch: research-index
index_commit: d407c949e90d51c404ca9060ee824a741a1b4356
system: Holstein/chain_4_A_f2_w1_g1.5
method: fixed M20 positive Riccati matrix-boundary full oscillator certificate and exact physical Rayleigh, warm from previously audited M18
prior: HOLSTEIN-AP4-F2-RICCATI-BDAGB-FULL-OSCILLATOR; research/certified-Holstein-AP4-N2-g1p5-full-oscillator-Riccati-BdagB
baseline: full actual E0 [-5.825950263766,-5.825950150819]t width .000000112947; QMBL GFMC -1.458(1)t/site
change: only fixed retained rank20 with same exact full-tail Riccati matrix comparator and positive congruence, complete original physical Rayleigh. Warm frozen rank18 q, positive deterministic extension, fixed 1800 steps as prior, one quantization; prelock exact proposal settings before computation, no scan.
gate: independently audited noninferior combined interval and absolute width <=1e-7t; stretch 1e-8t; if fixed attempt nonwin retain stronger old endpoints. No new phase or record claim.
budget: 1 CPU core / 15 min / 1 GiB RSS initially. Full exact arithmetic, preflight and stop on blockers. No WSL/GPU or external submit before user FP32 criterion and authority.
---
Direct smaller GFMC-exact-stochastic transfer; source and old proof in pinned index, no matching claim open. Audit from d407c949 de5444397fb4d2508160e809d338fd5094f53b467b33458b4bb013c434866eb9 clean.

**Done:** independent exact full physical and infinite tail PASS, E0 [-5.825950246518,-5.825950242134]t width 4.384e-9, both gates pass.

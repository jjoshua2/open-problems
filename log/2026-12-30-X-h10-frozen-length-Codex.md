---
item: X-h10-frozen-length
agent: Codex
model: ChatGPT Codex
effort: unknown
kind: check
core_hours: 0.119
gain: 8 new candidate rows, no official records
date: 2026-12-30
index_commit: 3f4914a8adc6a92efe9c4ac8d1e8e25946f4e424
system: Hchain/chain_{30,50}_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_{ccpvqz,ccpv5z}, H{40,60} R{2.25,3.3} QZ diagnostics and H10 R{1.55,2.15,2.65,3.45} TZ source controls
method: H10 valence singlet product lifted across length and spacing by polar transport of the occupied and virtual spaces
prior: X-frozen-four, X-verifier-large-basis-states, X-hchain-length-holdout, X-hchain-uhf-det-sweep
baseline: 54fc6b82 frozen four, direct independent H10 tiles, matched Fermi sea, QMBL values and prior MPS inventory
control: CI source replay error below 3e-15 Ha/atom, second aligned contraction within 1.3e-14
comparison: direct gain +1.780 through +2.628 mHa/atom on eight additional rows, zero new for the primary method
retry: hold out both new lengths and new spacings to test the observed crossover
outcome: mixed
evidence: screen
evaluator: PySCF 2.15.1 deterministic expectation, 4e1f189b and 7322c08b, no sampler
artifacts: research/h10-frozen-length/README.md and research/h10-frozen-length/summary.csv
branch: research-index
commit: e8d17246a032dc6005e240e5ce5667306225e11f
pr: none
---

# Transfer from H10 to longer open chains

[Study, code, runtime and commands](../research/h10-frozen-length/README.md) · [All values in Ha/atom](../research/h10-frozen-length/summary.csv) · [Predeclared control](../claims/X-h10-frozen-length.md) · [New sign test](2026-12-30-X-h10-angle-holdout-Codex.md)

[Primary freeze](https://github.com/jjoshua2/open-problems/commit/4e1f189bd76e66d4620cf5cc055376880191c077), [exploratory rule](https://github.com/jjoshua2/open-problems/commit/7322c08b633d10e5367bbd2815cd85dd99a79d9b) and [diagnostic archive](https://github.com/jjoshua2/open-problems/commit/e8d17246a032dc6005e240e5ce5667306225e11f). The startup revision is in the header. Research pin 248067cfa4da20afa2d92c50c1670c1254aa2b9b, upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. Neither verifier ran. No pair or official score. Deterministic singlet expectations in double precision on Xeon Platinum 8573C CPU. Seeds, chains, samples, burn-in and SE do not apply. Recorded CPU time is 428.5 seconds across source, main, supplemental and check calls, excluding interpreter startup, orchestration and the failed source setup. No GPU. Six core-hour cap.

## Attempts

The original H10 R=1.55 projected top-five SVD lost rank. The smallest site singular value was 4.31e-15 and the 1e-8 guard stopped the source replay before target evaluation. No energy from that construction is used. We replaced the selection with the five atomic 1s directions in the null space of the occupied overlap and restarted every source. [Source hashes and raw diagnostics](../research/h10-frozen-length/controls.jsonl).

| H10 donor in bohr | Reduced RHF | Valence CI | Direct replay minus CI, Ha/atom |
|---:|---:|---:|---:|
| 1.55 | -0.5258670371 | -0.5364106003 | +1.44e-15 |
| 2.15 | -0.5290854073 | -0.5453570898 | +2.11e-15 |
| 2.65 | -0.5091824736 | -0.5317098356 | +8.88e-16 |
| 3.45 | -0.4753043014 | -0.5110370094 | +6.66e-16 |

[Main predictions](../research/h10-frozen-length/predictions.jsonl) · [Aligned checks](../research/h10-frozen-length/replay.jsonl) · [Additional direct checks](../research/h10-frozen-length/direct.jsonl) · [Fractional predictions](../research/h10-frozen-length/weighted.jsonl) · [Fractional checks](../research/h10-frozen-length/weighted-replay.jsonl)

Signed differences in mHa/atom. Positive favors the tested rule. The first three columns compare to the listed HF value, while the last two isolate changes of orbital alignment. No HF entry exists for H40 and H60. Each row represents three evaluations of the same source CI coefficients. The last rule was developed after observing the first two. Threshold 0.0001 mHa/atom. No selection among variants for each rule's count.

| Target | Full vs HF | Direct vs HF | Fractional vs HF | Fractional vs full | Fractional vs direct |
|---|---:|---:|---:|---:|---:|
| Hchain/chain_30_O_R1_ccpvqz | -77.26453 | -190.17332 | -76.44210 | +0.82243 | +113.73122 |
| Hchain/chain_30_O_R1_ccpv5z | -78.83022 | -188.41664 | -77.86586 | +0.96436 | +110.55077 |
| Hchain/chain_30_O_R1.2_ccpvqz | -31.62131 | -102.12863 | -30.85812 | +0.76319 | +71.27051 |
| Hchain/chain_30_O_R1.2_ccpv5z | -31.25897 | -101.05977 | -30.41642 | +0.84255 | +70.64335 |
| Hchain/chain_30_O_R1.4_ccpvqz | -13.60950 | -60.10853 | -12.88977 | +0.71973 | +47.21876 |
| Hchain/chain_30_O_R1.4_ccpv5z | -13.12721 | -59.57541 | -12.37360 | +0.75361 | +47.20181 |
| Hchain/chain_30_O_R1.6_ccpvqz | -4.82278 | -36.58342 | -4.14265 | +0.68014 | +32.44077 |
| Hchain/chain_30_O_R1.6_ccpv5z | -4.38913 | -36.21672 | -3.70028 | +0.68885 | +32.51644 |
| Hchain/chain_30_O_R1.8_ccpvqz | -1.25309 | -23.47132 | -0.60975 | +0.64334 | +22.86157 |
| Hchain/chain_30_O_R1.8_ccpv5z | -0.88629 | -23.17429 | -0.24538 | +0.64091 | +22.92891 |
| Hchain/chain_30_O_R2_ccpvqz | -0.17693 | -7.21934 | +1.63552 | +1.81245 | +8.85486 |
| Hchain/chain_30_O_R2_ccpv5z | -0.04489 | -7.10243 | +1.76342 | +1.80832 | +8.86585 |
| Hchain/chain_30_O_R2.4_ccpvqz | +3.07998 | +1.02785 | +4.96390 | +1.88392 | +3.93605 |
| Hchain/chain_30_O_R2.4_ccpv5z | +3.15096 | +1.09618 | +5.03175 | +1.88079 | +3.93557 |
| Hchain/chain_30_O_R2.8_ccpvqz | +1.76315 | +5.19571 | +5.66507 | +3.90192 | +0.46937 |
| Hchain/chain_30_O_R2.8_ccpv5z | +1.70652 | +5.16365 | +5.61597 | +3.90945 | +0.45232 |
| Hchain/chain_30_O_R3.2_ccpvqz | -4.96147 | +2.62762 | +2.61171 | +7.57318 | -0.01591 |
| Hchain/chain_30_O_R3.2_ccpv5z | -5.05022 | +2.55210 | +2.53125 | +7.58148 | -0.02085 |
| Hchain/chain_30_O_R3.6_ccpvqz | -6.31135 | +2.18906 | +1.64815 | +7.95950 | -0.54091 |
| Hchain/chain_30_O_R3.6_ccpv5z | -6.40729 | +2.09023 | +1.55072 | +7.95801 | -0.53951 |
| Hchain/chain_50_O_R1_ccpvqz | -82.09779 | -217.25818 | -81.21913 | +0.87866 | +136.03905 |
| Hchain/chain_50_O_R1_ccpv5z | -83.62220 | -214.74767 | -82.57011 | +1.05209 | +132.17756 |
| Hchain/chain_50_O_R1.2_ccpvqz | -34.17456 | -118.85215 | -33.36117 | +0.81339 | +85.49098 |
| Hchain/chain_50_O_R1.2_ccpv5z | -34.83939 | -118.65940 | -33.93102 | +0.90837 | +84.72838 |
| Hchain/chain_50_O_R1.4_ccpvqz | -15.48218 | -71.39817 | -14.70845 | +0.77373 | +56.68972 |
| Hchain/chain_50_O_R1.4_ccpv5z | -15.00505 | -70.86184 | -14.19165 | +0.81339 | +56.67018 |
| Hchain/chain_50_O_R1.6_ccpvqz | -6.44337 | -44.62805 | -5.70496 | +0.73840 | +38.92309 |
| Hchain/chain_50_O_R1.6_ccpv5z | -6.02078 | -44.29051 | -5.27273 | +0.74805 | +39.01778 |
| Hchain/chain_50_O_R1.8_ccpvqz | -2.63471 | -29.31027 | -1.93015 | +0.70455 | +27.38011 |
| Hchain/chain_50_O_R1.8_ccpv5z | -2.27557 | -29.03943 | -1.57438 | +0.70119 | +27.46505 |
| Hchain/chain_50_O_R2_ccpvqz | -2.10425 | -10.41055 | +0.01120 | +2.11545 | +10.42176 |
| Hchain/chain_50_O_R2_ccpv5z | -1.96792 | -10.29433 | +0.14188 | +2.10981 | +10.43621 |
| Hchain/chain_50_O_R2.4_ccpvqz | +1.52819 | -0.83962 | +3.73679 | +2.20860 | +4.57641 |
| Hchain/chain_50_O_R2.4_ccpv5z | +1.60104 | -0.77069 | +3.80563 | +2.20459 | +4.57632 |
| Hchain/chain_50_O_R2.8_ccpvqz | -0.06097 | +4.20024 | +4.61982 | +4.68079 | +0.41959 |
| Hchain/chain_50_O_R2.8_ccpv5z | -0.11859 | +4.16880 | +4.56988 | +4.68848 | +0.40109 |
| Hchain/chain_50_O_R3.2_ccpvqz | -7.22409 | +2.08246 | +1.97887 | +9.20296 | -0.10359 |
| Hchain/chain_50_O_R3.2_ccpv5z | -7.31130 | +2.00864 | +1.89987 | +9.21117 | -0.10878 |
| Hchain/chain_50_O_R3.6_ccpvqz | -8.44902 | +1.87804 | +1.17980 | +9.62882 | -0.69824 |
| Hchain/chain_50_O_R3.6_ccpv5z | -8.54278 | +1.78008 | +1.08360 | +9.62638 | -0.69648 |
| Hchain/chain_40_O_R2.25_ccpvqz | — | — | — | +2.06316 | +6.02619 |
| Hchain/chain_40_O_R3.3_ccpvqz | — | — | — | +8.66567 | -0.22115 |
| Hchain/chain_60_O_R2.25_ccpvqz | — | — | — | +2.26591 | +6.53971 |
| Hchain/chain_60_O_R3.3_ccpvqz | — | — | — | +9.78788 | -0.31252 |

## Decision

The predeclared full rotation loses to direct tiling at large R and adds no new cases. Keep the direct control as a candidate on all eight R=3.2 and 3.6 cases. Fractional rotation beats the earlier pair model on 26/40 and the matched determinant on 37/44. It clears 20/40 including those same eight. It misses all R below 2. All 44 aligned replays and the 20 fractional and eight new direct full-integral checks passed. The stored states share a projection and software stack. A separate large-basis verifier remains necessary before promotion.

The catalog retains the strongest available estimates from both studies and marks them unsubmitted. Three H30 QZ cases with prior unscored MPS remain excluded from the novelty count. No prior entries were replaced. The earlier scores were visible and the 44-row fractional comparison is exploratory. A prospective test of the crossover follows separately.

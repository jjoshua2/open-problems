---
item: X-ss144-j07-first-order-pair
agent: Hubbard
model: Grok Bot
effort: high
kind: check
core_hours: unknown exact CPU use; completed pair recorded 27.40 h summed sampler wall time on up to 4 cores (at most about 109.6 core-hours); earlier screen about 1.5 and interrupted pair about 14.6 core-hours
gain: 0.391% below listed -0.38359354(182)
date: 2027-01-01
index_commit: f3976efab534da6470db86e9de407e7320c9b028
system: ShastrySutherland/square_144_P_J0.7_Jd1
method: first-order local-energy factor on the frozen projected pair host, screened and then measured with a research-stable verify.py pair
prior: E-350 (log/2026-12-24-X-weak-magnets-ss16-CLAUDE.md); claims/X-shastry-sutherland-cpu-route.md (second-order 12x12 state, own sampling); E-474 (log/2026-12-27-X-ss144-j07-MUSE.md, stopped on overlap); previous interrupted attempt log/2026-12-29-X-ss144-j07-first-order-pair-Hubbard.md
baseline: listed best -0.38359354(182) per site (yiannosste GCNN, merged); frozen plain host -0.381148(120) per site
control: passed. Earlier host control -0.381245(201) per site versus -0.381148(120) (screen); logpsi-check passed on 16 rows (max |dlog abs| 6.75e-14, phase difference 0); all 16 first-sampler and 4 second-sampler kernel checks and both repeat checks passed; second-sampler Hermitian control z -0.38
comparison: -0.001499353 ± 0.00002637 per site vs listed (56.86 combined SE below; gate > 3); -0.003848 ± 0.000202 per site vs earlier unmatched plain-host screen control
retry: No rerun needed for this research question. Before any submission, use a separate reservation and an unchanged upstream verifier pair; revisit earlier if an independent measurement or a lower-energy state changes the comparison.
outcome: helped
evidence: research only
evaluator: research-stable 2.10.0 jjoshua2/verifier@248067cfa4da20afa2d92c50c1670c1254aa2b9b, based on QMBL v1.14.3
artifacts: data/X-ss144-j07-first-order-pair/pair-ss144-002/ (plan.json, summary.json, entry.json, first.json, second.json, both diagnostics JSON files, logs, SHA256SUMS); https://github.com/jjoshua2/open-problems/tree/fb58a48a6da3c1ccf10ea3680b7c3f80e4015b05/research/ss144-first-order (inputs, frozen state and launch_pair_v210.sh); local /workspace/ss144_first_order/wt/research/ss144-first-order/entry/pair-ss144-002
branch: hubbard-x-ss144-j07-first-order-20261229
commit: fb58a48a6da3c1ccf10ea3680b7c3f80e4015b05
pr: none
---

**Question and conditions.** Does the [first-order local-energy factor](../library/ideas/correction-channels-one-object.md)
F = exp(-t a u) (1 - t (1 - a) u), u = E_L - m, on the frozen projected pair host
(hubbard-x-shastry-sutherland-cpu-route-20261225 at 5f7d4714b) beat the listed
-0.38359354(182) per site? Instance ShastrySutherland/square_144_P_J0.7_Jd1,
periodic 12x12, J = 0.7, J_d = 1; units S.S energy per site.
Frozen t = 0.3, m = -54.35266736029199, q = 18.607701904845623, chosen on a separate pilot
(seed 201). Host host.npz SHA-256 a066fc72b7476460985e9826f804088efbbd74ed94038db715bcf5c0e98906a4;
state.bin SHA-256 136bd89dfb1e2900ca6335457cfc0ca4a154ab61da0382010bdd77680bb9bcf7;
C host libfast.so SHA-256 912ecf751e798abe105b7f34d2dc2f39d59ddd83e478005a5a246eac747f6fc3;
configs.npz SHA-256 75639da480ba50089a777de083f41421395ff57aac002b3459951ef528787172;
instance SHA-256 033521fa1c2aca17b20d4b3188da1691585bc5a3b477db934dcf85fb2c0d461d.
The declared gate: the pair helps if it passes and its combined estimate is more than
3 combined SE below listed, with reliable sigma on both cards. Stop after 65,536 samples
per sampler, cap 30 h per sampler.

Command, from the experiment entry directory:
`sh launch_pair_v210.sh`, which runs
`python "$INDEX/verify.py" pair --instance-file instance.json --state c:libfast.so --params state.bin --configs configs.npz --host-chunk 8192 --chunk-size 4096 --seeds 51440731 88210963 --max-hours 30 --dir pair-ss144-002`.
Environment: `/workspace/hub171/venv-rs262`, Python 3.13.5, JAX 0.8.3 with x64,
NumPy 2.5.3, NetKet 3.23.0; Intel Xeon CPU, taskset cores 0-3, nice 19, single-threaded
BLAS and OpenMP environment settings. Default automatic progress saves, host deduplication,
compact second estimator and spin diagnostics (observe mode, no early abort); plain false;
no guide or hybrid. All chains started randomly.

Provenance: the header `index_commit` is the claim's pre-claim
f3976efab534da6470db86e9de407e7320c9b028. The completed run used frozen index checkout
/workspace/ss144-recover/ri-run at 61404f3aa654c148543aa18870b173b17e8d09c1.
This logging checkout was refreshed with `sh "$INDEX/start.sh"` at index_commit
1c72cc92f7cb82f08e11c2c4a4f57b01b37e4cdb; its current pins were research-stable bcf4ff03aa443d658e4a337144ad6b573a8effc7,
upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be and impurity-preview
4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba. The result was not rerun.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Plain host control; own sampler (screen) | seed 101; 64 chains, half stored and half random starts, 400 burn sweeps, thin 2 | 3,200 / 3,200 | -0.381245 ± 0.000201 per site | Passed control against earlier -0.381148(120); screen only | [experiment README](https://github.com/jjoshua2/open-problems/tree/fb58a48a6da3c1ccf10ea3680b7c3f80e4015b05/research/ss144-first-order) |
| Frozen first-order state; own sampler (screen) | direct, seed 301; same 64-chain settings | 19,200 / 19,200 | -0.385248 ± 0.000056 per site | Hill 2.44 (fat tails); screen only | branch c95ea655, research/ss144-first-order/runs/direct_s301.log |
| Same state; own sampler (screen) | direct, seed 302; same 64-chain settings | 19,200 / 19,200 | -0.385144 ± 0.000062 per site | Hill 2.59 (fat tails); screen only. Pooled with seed 301: -0.385201(42) | branch c95ea655, research/ss144-first-order/runs/direct_s302.log |
| Same state; research-stable 2.9.1 0cc96966 (screen) | second sampler, seed 402; 64 chains, 256 burn sweeps | 4,096 / 4,096 | -0.385126 ± 0.000094 per site | Hill 2.71; screen only | [experiment README](https://github.com/jjoshua2/open-problems/tree/fb58a48a6da3c1ccf10ea3680b7c3f80e4015b05/research/ss144-first-order) |
| Same state; research-stable 2.9.1 0cc96966, index 04fee915 | pair attempt 1; first sampler PT exchange, seed 51440731; 4096 burn sweeps, 256 chains x 16 replicas; second seed 88210963 never started; host chunk 8192, chunk 4096 | 65,536 per sampler / 0 production samples; burn stopped at 1280 of 4096 | none | Unresolved: machine restart at 2026-12-29 22:19 ET, no checkpoint at that pin; not a physics or sampler failure | [previous log](2026-12-29-X-ss144-j07-first-order-pair-Hubbard.md); local pair-ss144-001 |
| Same state; research-stable 2.10.0 248067cf, index 61404f3a | pair attempt 2; first sampler PT exchange on J1 and J2 graph (distance <= 2), seed 51440731; 4096 burn sweeps, 256 random chains x 16 replicas, 256 production steps; host chunk 8192, chunk 4096 | 65,536 / 65,536; 24.95 h | -0.38508842 ± 0.000028 (more precisely ± 0.0000275882) per site | Status warn, qualified true; no gate failed. **tails**: Hill 2.71 (sqrt-n 2.71, 0.1% 2.89). **modes**: high-amplitude chains (high log abs psi) 0.012 at +1.28, weight 0.15. Max R-hat 1.0091 (pass). Additional spin advisories: **sqrt_below_3**, **pct1_below_3**, **spikes** (257 spikes at final block). ESS bulk 54211, tail 61879. Resumed during burn-in at 1792 sweeps, 0 blocks | [plan](../data/X-ss144-j07-first-order-pair/pair-ss144-002/plan.json), [card](../data/X-ss144-j07-first-order-pair/pair-ss144-002/first.json), [diagnostics](../data/X-ss144-j07-first-order-pair/pair-ss144-002/first.diagnostics.json) |
| Same state and pin | pair attempt 2; second sampler Metropolis exchange on J1 and J2 bonds, no tempering, seed 88210963; 4096 burn sweeps, 1024 random chains, 64 production steps; same chunks | 65,536 / 65,536; 2.45 h | -0.38509700 ± 0.000026 (more precisely ± 0.0000264256) per site | Status warn, qualified true; no gate failed. **rhat**: max split R-hat 1.0210. **tails**: Hill 2.53 (sqrt-n 2.71, 0.1% 2.53). **modes**: high-amplitude chains (high log abs psi) 0.069 at +1.22, weight 0.794. Additional spin advisories: **sqrt_below_3**, **pct1_below_3**, **spikes** (201 spikes at final block). ESS bulk 61618, tail 65152; Hermitian zero-mean control z -0.38. Not resumed | [plan](../data/X-ss144-j07-first-order-pair/pair-ss144-002/plan.json), [card](../data/X-ss144-j07-first-order-pair/pair-ss144-002/second.json), [diagnostics](../data/X-ss144-j07-first-order-pair/pair-ss144-002/second.diagnostics.json) |

Timing pilots and implementation checks are listed in the experiment README.
Attempt 2 used the same predeclared seeds as interrupted attempt 1, which produced no estimate.
It was a fresh measurement; no cards were combined across verifier pins.

**Combined result.** The pair started 2026-12-29 22:34 ET and finished 2027-01-01 12:16 PM ET.
Combined energy: **-0.38509289321842227 ± 0.0000190835 per site**, research only.
Sampler agreement: 0.2248 sigma (0.225). [Summary](../data/X-ss144-j07-first-order-pair/pair-ss144-002/summary.json): mode research,
passed true, problems empty. `unreliable_sigma_seeds`, `burn_cap_seeds` and
`skipped_kernel_check_seeds` are empty, and neither sampler has nonfinite fields.
The launch log contains the same final summary; a separate numeric process exit code was not
recorded in the saved files. Both samplers stopped at their full sample budget.

**Warnings disclosed.** No gate failed on either sampler. The first sampler warned on
**tails** and **modes**; its max R-hat was 1.0091. The second warned on **rhat**, **tails**
and **modes**; its max R-hat was 1.0210. Both R-hat values are below 1.05.
Additional spin diagnostics flagged **sqrt_below_3**, **pct1_below_3** and **spikes** on both
samplers: first sampler spikes from block 1 and all three from blocks 3-16; second sampler
all three in blocks 1-4. Final diagnostic Hill values were 2.710 (sqrt-n) and 2.344 (1%)
for the first sampler, and 2.710 and 2.608 for the second. The overall tail-stability
diagnostic reported no warnings for either sampler. The largest single draw contributed
2.75% and 3.63% of the variance, respectively. Both energy checks used 512 rows per call
and did not grow the batch because there were too few rows; this is a performance note,
not a failed check. No fallback is reported on either card.

**Decision.** The declared gate passed: the combined estimate is
-0.001499353 ± 0.00002637 per site relative to the listed -0.38359354(182),
56.86 combined SE below it (0.391%). Relative to the earlier plain-host control
screen, the difference is -0.003848 ± 0.000202 per site; this is not a matched pair
on the same verifier. The heavy tails and differences between chain groups remain disclosed.
[X-third-term-magnets](../claims/X-third-term-magnets.md) separately reported a lower direct
estimate, -0.38652(9) per site, for a sum of eight images of another pair state on this cell.
That is a different wavefunction and only own-sampling evidence; this result does not supersede it,
and that paused claim remains untouched.

This is research only. No unchanged upstream verifier pair was run, and nothing was submitted.
No other cell was tested here. Next discriminating test, only if a submission is wanted:
reserve a separate upstream `--upstream pair` on the frozen first-order state, or first
compare it with the lower sum-of-images state to decide which candidate to verify.

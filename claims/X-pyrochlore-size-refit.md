---
item: X-pyrochlore-size-refit
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:51Z
branch: research/pyrochlore-size-refit
index_commit: 0d713b536cd46ed1ff1c7a69b3edc65e7cd54cda
system: Heisenberg/pyrochlore-2x2x6_96_P and Heisenberg/pyrochlore-3x3x3_108_P
method: Global quadratic refit then retained versus reset bond directions on a positive bridge
prior: X-spin-node-transfer, X-retained-direction-large, X-trained-cubic-magnets
baseline: 60ea2a5484b5bca83538671f8f8b84acee0207a2 bounded second-order checkpoints #245 c64aa34c and #325 3274734c
change: Free the two linked polynomial weights, then test the incremental effect of keeping the previous direction in a bond response fit with projected variance diagnostics.
gate: Require greater than 3 paired chain SE lower energy per site, same sign on two fresh seeds and stable chain omissions. Compare against the queued value separately at 3 combined SE. Inspect tails, mixing and parent recovery before promotion. Only count a new record after a clean frozen verifier pair.
budget: CPU up to 3 core hours for staged screens on two cells. Stop on failed numerical controls or unstable effects. Consider a pair only after a credible screen and throughput check.
---

**Overlap check.** The prior signed transfer failed both pooled tail checks on 96. X-trained-cubic-magnets covered pyrochlore 64 and shuriken 96. Neither active 1024 nor 384 job overlaps. No changes to queued states. Checked the index and upstream entry heads through GitHub. Research pin 248067cf.

2026-12-30 19:04 UTC. [Frozen fit, all controls and results](https://github.com/jjoshua2/open-problems/tree/df6f624d1d63ca8e936d2bce0084bd2a048b32cb/research/pyrochlore-size-refit) beat #245 and #325 in own sampling, by 362 ± 36 and 430 ± 38 millionths/site with provisional queue uncertainties. The dense 108 tail fixture needed two independent off-node reconstructions. No draw excluded. [Two research jobs](https://github.com/jjoshua2/open-problems/actions/runs/52819291578) started on the extended weights. 96 uses stable 248067cf, seeds 8809601/2. 108 uses the [PR 33 preview](https://github.com/jjoshua2/verifier/pull/33) at 8cd69713, seeds 8810801/2. Hybrid, full 4096+16 and 65536 per sampler, 4 hours per sampler, 335 minutes per pair. Keep preview separate. Do not duplicate. No queued files changed.

The exploratory three-step matched test suggests retaining history matters more with the diagonal products included. Confirm with frozen weights (ablation96 SHA-256 be4c7a4fd1bbdf45143820b8d70422bfd1a6f4bf99aa6ec1e85daa581524c378 and ablation108 7e5818ef5a58e6495f9c1e81ee8dea8d0009454de0479e86d3670ba7daf609a0). Primary contrast is combined retained minus reset after three steps at identical ridge 0.2. Same gate on fresh 396000+N and 397000+N, 64 × 384 each, within existing screen budget. Keep separate from initial estimates.

2026-12-30. [Screen log and live pair handoff](../log/2026-12-30-X-pyrochlore-size-refit-Codex.md). Extended minus bounded parent per site in millionths, 96 −391.6 ± 17.6 and 108 −473.6 ± 29.7. No verified record yet. Inspect both existing jobs and preserve all cards before any ranking. Never start a duplicate.

2026-12-30 20:39 UTC. 108 passed the PR 33 research preview at −0.49143359 ± 0.00002138 per site. Warnings for tails, R-hat and modes. No unreliable sigma flag. 96 remains in progress. [Evidence](https://github.com/jjoshua2/open-problems/tree/1d70f30640efa72674e77700b18c2aec0eb0467e/research/pyrochlore-size-refit/evidence/108). Do not repeat either job.

2026-12-30 22:40 UTC. [96 primary evidence](https://github.com/jjoshua2/open-problems/tree/50cf77542f5c10a7c30e8ef8811f498297cd4933/research/pyrochlore-size-refit/evidence/96). Both samplers finished. The second sigma is unreliable. No submission. Test the already frozen extvar state once on 96. It uses a 0.1 squared-residual penalty, a distinct wavefunction with 28% less sampled variance (0.003684 vs 0.005134) and a smaller energy gain. Original screening estimate −0.49746614 ± 0.0000208. Both screening seeds cleared the queue at 3 combined SE and every omission favored it. Keep the baseline state, all warnings and the first verdict intact. Use current research-stable 986670bb, new seeds 8909601 and 8909602, same sampling plan, 4 hours per sampler, 335 minutes for the pair. Require no unreliable SE, both samplers qualified, no nonfinite values and >3 combined SE below #245. Stop after this pair whatever the outcome. No joint estimate across states.

[Variance pair](https://github.com/jjoshua2/open-problems/actions/runs/52855411468/job/163623277710) · [Distinct checkpoint](https://github.com/jjoshua2/open-problems/tree/fe62e1ebd1ae7eb7c64ff82a8c430d000b4fa66a/research/pyrochlore-size-refit) · [Frozen plan](https://github.com/jjoshua2/open-problems/blob/38b2ac3b3616e896814cfc40956f46666e3b6af3/research/pyrochlore-size-refit/variance-plan.json). Launched at 22:43 UTC on December 30. The primary 96 result stays flagged.

2026-12-31 00:14 UTC. [All three pairs](../log/2026-12-30-X-pyrochlore-size-refit-Codex.md) are complete. The lower-variance fit on 96 qualified at −0.49747003 ± 0.00001818, 286.25 ± 33.55 millionths per site below #245 with the queued SE. Both samplers raised tail warnings. The second also warned on thermalization, R-hat and modes. Neither flagged an unreliable uncertainty. The primary 96 fit stays withheld. No additional measurement is running or planned. Keep the 108 preview and 96 research pair separate. Neither counts as a new official record. See the log for packaging checks and links.

---
item: X-sc7-rs5-pair-amplitude
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: 0.3
gain: 0.0105 percent below listed on HEG3D/sc_7_P_7_0_5
date: 2026-12-29
index_commit: 79ce0bab94f9c635b3902a31a6c2c41c9d6a0d8b
system: HEG3D/sc_7_P_7_0_5
method: frozen trained smooth periodic pair-amplitude state (states/rs5_b3.txt) measured with a research-stable verify.py pair
prior: log/2026-12-29-X-sc7-rs2-rs5-pair-amplitude-Hubbard.md (rs 2 pair helped; rs 5 screen only). New here: the full research pair on the frozen rs 5 state.
baseline: listed HEG3D/sc_7_P_7_0_5 -0.0664225(5) Ha/e; frozen state states/rs5_b3.txt sha256 e40e907008de6ff4f7ee21e551603e9ed1dfc74e0a33e9de765499686175454b at 542f8a44; screen pooled -0.0664300(6)
control: passed. Packaging check, JAX vs engine ln|psi| on 256 rows median 3.6e-15, max 5.1e-14; logpsi-check passed on 64 configs, max |d log|psi|| 5.4e-14. The same packaging and launch reproduced the rs 2 pair in the prior log.
comparison: combined -0.0664295(17) Ha/e is 6.95 uHa/e below listed, 4.0 combined SE (gate more than 3). Samplers agree to 1.12 SE. The pair agrees with the screen -0.0664300(6).
retry: none needed for the research pair. An upstream rehearsal (--upstream pair, v1.14.3) is the next step before any submission; the tails warnings should be disclosed.
outcome: helped
evidence: research only
evaluator: research-stable 2.9.1, jjoshua2/verifier 0cc96966e85493fce7f28d19c43e365bd15eec0d, JAX 0.8.3, CPU FP64
artifacts: https://github.com/jjoshua2/open-problems/tree/57b2652e9e110f3030c7b7502ab06b6aa9cb7029/research/sc7-rs2-rs5/entry-rs5 (launch_pair.sh, params.npz, configs.npz, instance.json, pair-sc7rs5-001/)
branch: hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229
commit: 57b2652e9e110f3030c7b7502ab06b6aa9cb7029
pr: none
---

**Question and conditions.** Does the frozen trained pair-amplitude state rs5_b3, which passed only the own-sampler screen, beat the listed energy of the polarized 7-electron simple-cubic gas at rs 5 in a full research pair? Energies are Ha per electron. The state was frozen before this claim and not refitted. entry-rs5/ was built with package.py 5 states/rs5_b3.txt, the same script used for the rs 2 entry. params.npz sha256 9acd81246d947533f7e7a7d9c9a93c15c39c37871255149305be3ad271425c9c, configs.npz sha256 3229e8f9d0caf438be9267746a675edcea872483394bfe12363282f1fa77e0d2, instance.json sha256 729e3a1a9b1f66ccf57f735a692f456f4272e0cd5b79f583258e3f646bff0fa2 (official sc_7_P_7_0_5 instance), state.py sha256 cd3c9eae68a16f3cd1b8b7dbd34c45b5d06d67dcebde3c53ec14eb4869e2a16d.

Pair command, from entry-rs5/: `verify.py pair --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz --chunk-size 16 --heg-workers 2 --heg-residuals --seeds 70512291 70512293 --max-hours 4 --dir pair-sc7rs5-001`, run with the index checkout at 838765a8 (verifier pin 0cc96966), one BLAS thread, nice -n 19, 8-core CPU host. Seeds are fresh and differ from the rs 2 pair. Wall time 92 s and 293 s. Stop rule: the declared gate, one pair only.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| rs5_b3, rs 2.9.1 0cc96966 | logpsi-check, 64 configs | 64 / 64 | max \|d log\|psi\|\| 5.4e-14 | pass | entry-rs5/pair-sc7rs5-001/logpsi.log |
| rs5_b3, rs 2.9.1 0cc96966 | first sampler, all-electron moves, revrev, seed 70512291, burn 2,000, 128 chains, chunk 16, 2 workers | 65,536 / 65,536 | -0.0664279 ± 0.0000022 Ha/e | warn, qualified; tails warn, Hill 2.82; R-hat 1.0048; ESS 53,318; 7 other sampling gates pass; 9/9 physics gates | entry-rs5/pair-sc7rs5-001/first.json |
| rs5_b3, rs 2.9.1 0cc96966 | second sampler, one-electron moves, fdpsi, seed 70512293, burn 14,000, 128 chains, chunk 16, 2 workers | 65,536 / 65,536 | -0.0664317 ± 0.0000026 Ha/e | warn, qualified; tails warn, Hill 2.94; R-hat 1.0046; ESS 43,949; 7 other sampling gates pass; 9/9 physics gates | entry-rs5/pair-sc7rs5-001/second.json |
| Pair combination | agreement 1.12 SE | 2 / 2 | -0.0664295 ± 0.0000017 Ha/e | exit 0, passed true, no problems, no unreliable sigma, no nonfinite fields, no HEG advisories | entry-rs5/pair-sc7rs5-001/summary.json |

The first sampler alone is 5.4 uHa/e below listed (2.4 combined SE) and the second 9.2 uHa/e (3.5 combined SE). heg_diagnostics.kinetic rms is 0.007 uHa/e on the first card and 0.006 uHa/e on the second. The diagnostic bands show a replicated negative slope near charge_h4.5 and charge_h5 on both samplers, as at rs 2. The cards carry the plausibility note that a result below a non-variational reference needs a second measurement; the pair itself is that second sampler.

**Decision.** Helped, research only. On HEG3D/sc_7_P_7_0_5 the full research pair gives -0.0664295(17) Ha/e, 6.95 uHa/e below the listed -0.0664225(5), which is 4.0 combined SE, above the declared gate of 3. Both cards warn on tails (Hill 2.82 and 2.94), consistent with the screen (Hill 3.1 to 3.4) and the direct |psi|^2 check (2.90); sigma is reliable on both. Nothing was submitted. data/our-results.csv now records the pair value in place of the screen value. Next test: an upstream v1.14.3 rehearsal pair before any submission decision, which belongs to the submission workflow.

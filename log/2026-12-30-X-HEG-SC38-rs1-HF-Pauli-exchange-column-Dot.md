---
item: X-HEG-SC38-rs1-HF-Pauli-exchange-column
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: author hosted census13.091s, peer6.519s, CPU/RSS telemetry unavailable
gain: rigorous non-HF probability lower gain≥.042512551362030221, mean count lower≥.131727096068434379
date: 2026-12-30
index_commit: 3f4914a8adc6a92efe9c4ac8d1e8e25946f4e424
system: HEG3D/sc_38_P_19_19_1
method: fixed full HF-column norm bound retaining Pauli blocking and like-spin exchange cancellation with certified entire continuum tails
prior: research/certified-HEG3D-balanced-SC38-54-66-114-unconditional-HF-depletion/independent/README.md; research/certified-HEG3D-HF-shell-mean-occupation-refinement/independent/README.md
baseline: prior strict U20.501338150486 total, HF lower21.531630131362, old B44.397010580206856371, non-HF probability≥.023350996672186968 and mean≥.046701993344373936
control: passed exact literal source and prior identities, all703 pairs, all25,263,008 candidates, full finite hist/reciprocal infinite tail; same-R16 unblocked B42.197154079156531949 and probability≥.024538477907594030
comparison: full norm² upper15.055175982487324198, non-HF≥.065863548034217189, mean count≥.131727096068434379. Fixed absolute/relative/2× gates PASS.
retry: held-out distinct larger shell with exact orbit compression, not further cutoff tuning
outcome: helped
evidence: certificate
evaluator: exact Pauli and antisym squared direct−exchange, analytic full tails, independently directed rational bounds, exact HF projection inequality
artifacts: research/certified-HEG-SC38-rs1-HF-Pauli-exchange-column/independent/README.md and both manifests
branch: research-index
commit: same archive revision
pr: none
---

Actual continuum simple cubic Γ rs1 fixed19+19. Exact full 25,263,008 candidate transfers; unlike12,972,896 with10,986 blocked; same12,290,112 with10,344 blocked and170,856 exchange-zero,12,108,912 nonzero. 463 direct and19,818 antisym bins. Like unordered hole pairs, ordered outgoing transfers factor1/2 applies to full global sum with rigorous complement. Tail all omitted rows bounded, never a physical cutoff. New rigorous p_nonHF and mean count floors for any true fixed-sector ground density; P2≥αpHF conditional only, no unconditional P2, no actual promoted fraction or norm, spin/momentum/phase/TDL/energy. Author b3d42858fd40faa953d726bf1881f7056a9488fc; peer8185febbf4c64b1dbc5ad81593eff6264d0c0959.

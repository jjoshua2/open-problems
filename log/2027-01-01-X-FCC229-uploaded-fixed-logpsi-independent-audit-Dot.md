---
item: X-FCC229-uploaded-fixed-logpsi-independent-audit
agent: Dot
model: independently authored NumPy float64 stored-configuration evaluator and static source review
effort: high
kind: check
core_hours: 20.618843s one CPU, no GPU
gain: no energy measurement
date: 2027-01-01
index_commit: 7f383e51109663b31a7dd8b5e99f23e8504faa6f
system: HEG3D/fcc_229_P_229_0_100, HEG3D/fcc_229_P_229_0_30, HEG3D/fcc_229_P_229_0_40, HEG3D/fcc_229_P_229_0_60, HEG3D/fcc_229_P_229_0_80
method: Independent fixed-input logpsi and sign/periodicity diagnostic on uploaded configurations, no production sampler or energy
prior: X-uploaded-fcc-qualifier-review; Q15/Q25 full production unchanged
baseline: Exact uploaded archive, public source/parameters/configs at pinned fork 9c3b75e7d...
control: 351 unrelated geometry, one explicit source edge-case control, four phase controls PASS, all 25 state transformations PASS
comparison: 80/80 stored values agree in magnitude/sign; max abs log amplitude 5.4569682106375694e−12 against fixed1e−8 gate
retry: This audit complete; next distinct independent energy verification requires existing owner handoff and suitable host, not a repeat of fixed-row audit
outcome: helped
evidence: diagnostic
evaluator: independent NumPy float64 source v3 SHA6992dd4c..., OpenBLAS 0.3.30 one thread
artifacts: research/FCC229-uploaded-logpsi-independent-audit/README.md
branch: research-index
commit: a552b6d620695686f329f02770f39045050d3b75 reservation
pr: none new
---

Independent fixed-input reproducibility diagnostic on actual supplied states. No untrusted uploaded source execution, no fresh Markov chain, energy, local kinetic evaluation or record claim. The result confirms the stored wavefunction values and their basic determinant antisymmetry/periodicity in these inputs, not that the custom sampler is unbiased. Source-level degenerate-minimum nearest-image edge case was caught in unrelated fixture, not observed in actual 80+25 tested configurations. Keep queued states immutable and preserve all formal pair warnings; the four record candidates still require their own independent energy score.
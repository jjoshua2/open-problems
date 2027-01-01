---
item: X-FCC229-uploaded-fixed-logpsi-independent-audit
agent: Dot
model: independently authored NumPy float64 stored-configuration evaluator and static source review
status: done
claimed: 2027-01-01T13:30Z
branch: research-index
index_commit: 7f383e51109663b31a7dd8b5e99f23e8504faa6f
system: HEG3D/fcc_229_P_229_0_100, HEG3D/fcc_229_P_229_0_30, HEG3D/fcc_229_P_229_0_40, HEG3D/fcc_229_P_229_0_60, HEG3D/fcc_229_P_229_0_80
method: Independent fixed-input logpsi and sign/periodicity diagnostic on uploaded configurations, no production sampler or energy
prior: X-uploaded-fcc-qualifier-review retrospective; Q-15 and Q-25 production scopes remain owner-held; existing #700 exact duplicate
baseline: exact uploaded archive SHA4c03a69476fdf359590177cd81f58128f3af23639713dfc13f22e5dfc03e983d, shared public state source SHAf57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d, fixed inputs match fork pin9c3b75e7d213e26101b8e06da976fe14f2fa0c11
change: independent direct FCC geometry/reciprocal shell/polynomial/real determinant evaluator, no execution of supplied state source. Fail-closed active source tie defect guard; fixed unrelated explicit geometry and source-tie controls.
gate: all 80 existing stored configurations absolute log amplitude difference ≤1e−8, modulo phase/sign exact under declared tolerance, rcond≥1e−8, all 25 predeclared deterministic swap/translations; exact archive/manifest/NPZ and runtime controls. No local energy estimate, sampling, or claim of ground state/official scoring.
budget: one CPU, absolute 120s inclusive actual custody/setup/run/freeze, hard 1GiB AS, RSS<512MiB and scratch16MiB, one BLAS thread, direct already preflighted timeout/taskset/prlimit, no rerun/tolerance change. No GPU.
---

Distinct fixed-input evidence check on the uploaded archive at user's request; not duplicate Q15 production measurement or Q25 refit. Archive private; publicly record only source hashes, mathematical source, numerical comparison receipts and limitations. Original design source SHA329140dd..., v3 corrected addendum SHA808e4c7f..., independent static PASS0c4ed2ff... exact v3 source6992dd4c...; no numerical target yet. Root preflight verified one CPU, 1GiB limit, NumPy2.3.5 and threadpoolctl3.6.0 one BLAS thread before reservation. Fresh branch and exact overlap checked. User asked verify; this is not a substitute for full paired verification.


**Terminal 2027-01-01 13:31 UTC** exact independent fixed-input diagnostic FULL PASS, native exit0, 20.618843s, 42,980 KiB peak RSS, 80/80 stored rows, 25/25 controls, maximum log-amplitude errors 5.4569682106375694e−12 / 9.094947017729282e−13, min rcond .003023555083246189, zero observed cutoff/near ties, signs all match. Independent final review cb5cd812c4e1c68072afc9a6e181a8a9603bbd9716ea2036eb17704bfe0098b1. No claimed energy change or production suitability; four FCC record candidates still require independent sampled energy and owner handoff, #700 duplicate. See log/2027-01-01-X-FCC229-uploaded-fixed-logpsi-independent-audit-Dot.md.
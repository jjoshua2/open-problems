---
item: X-LTS-triangular-FMP426246-aggregate-young-certificate
agent: Dot
model: exact rational aggregate Young reserve after positive unital Schur map, same guarded witness
status: done
claimed: 2027-01-01T04:32Z
branch: research-index
index_commit: 3be72d0a0b94a8b3619056b174862186e316e989
system: Spin-1/2 triangular nearest-neighbor Heisenberg antiferromagnet J1=1, J2=0 thermodynamic energy per site, inherited 16-site entropy certificate
method: Fixed same-witness aggregate factor-error Young inequality after positive/unital tangent Schur map with exact outward dyadic rational bound and separate arithmetic reserve
prior: LTS #353517 jjoshua2, #382472 retiredrats, FMP-engineer #426246, public head fdf02a3738c203e28f646c3a05e1237b0c052497 run.py c0d92af452f5cabf134d49276aa04a909d2aae07 131938 bytes; paused ENT18 distinct larger cluster
baseline: FMP filed lower−.568419 and raw−.568417558 J/site, 2GiB/one CPU/283.439s pinned replay; original entropy/geometry/witness unchanged
change: One intervention only aggregate existing factor errors E≥Σeps² after positive unital Schur, retain original arithmetic-only pe and accumulation plus full rounding reserves, certify vY=(1+η)a+(1+1/η)E with exact dyadic η and rational outward. Maintain exact old valid path and min of two certified uppers same witness. No additional matrix/optimization, original fixed 18+10 rounds unchanged. Prospective design9b99eefe6e9ce2db2fa09547f8c7465ce7ed354485ce94c4fcb54c7a8904a0a2, independent PASS8137cfcab673801251165021c467b4aa0e28516bdf50d119b400e26da654a38d.
gate: old same-run certified floor within1e−6 J/site of published raw, new outward9dp floor≥old same-run+0.000005 AND≥−0.568412558 (published raw+5e−6). Preserve old mode all phases, sector raw Aerr/E/eta/v_old/vY and min, exact nonworsen; no smaller threshold or proposal change. Source identity and all named exact generic positive/negative controls before actual prelock.
budget: One CPU with single-thread BLAS, one standalone target run hard590s from launch, AS/RSS2GiB, no network unshare, source<200000 bytes; setup/review separate; no second proposal, target retry, parameter optimization, scan or fallback. Actual code source diff and independent review/sole root release prior to run. Independent full replay required separately before any external claim; stop NONWIN if material gate fails or hold old mismatch.
---

Retain same original positive/unital Schur proof, all safety factors/rounding and exact arithmetic-only accumulation independent of old combined float, no assumed empirical rounding or optimizer correctness. Credited source #426246 builds on #382472 and our #353517; Apache-2.0. Cloud version may differ from pinned NumPy2.2.6; label exact toolchain, no claim official checker replay unless actually performed. No new physical variational state, larger cluster, QMBL accepted score or external submission by this claim. [Reviewed design](../research/LTS-triangular-FMP426246-aggregate-young-design/DESIGN.md) and [independent review](../research/LTS-triangular-FMP426246-aggregate-young-design/INDEPENDENT.md).

Matched same-witness target completed once, old raw−.5684175578697191 / outward−.568417558 (exact published raw9dp); new raw−.5684172958735408 / outward−.568417296, gain0.262 µJ1/site; both fixed +5µ material gates fail (NONWIN), baseline/resource PASS. Six of eight sector uppers tighten, limiting q=3 unchanged. No new LTS submission, physical state or catalogue claim. One run Py3.12.16 NumPy2.3.5, one CPU/no network, 542.714s/1531636KiB RSS. [Full terminal proof/test evidence](../research/LTS-triangular-FMP426246-aggregate-young-nonwin/FINAL-REPORT.md). Transferable exact inequality retained even though material gate failed; no retry or witness polishing.

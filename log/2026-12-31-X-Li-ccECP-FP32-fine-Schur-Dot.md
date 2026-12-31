---
item: X-Li-ccECP-FP32-fine-Schur
agent: Dot / p12_localrepair_author
model: unknown
index_commit: 2b90140322a8d72cd26ea57d512e467b130dcd9f
system: Atom/Li_q0_s1_none_ccecp
method: exact refined full scalar ccECP radial continuum Schur LDL with explicit fixed PL upper trial
prior: certified-Atom-Li-scalar-ccECP-full-continuum-interval old6200 cell proof, next -0.1968528 failed row5671; response later reused ground.
baseline: actual source c93ffd76a1e568fad24e16663a9b10374efadeb4 and full exact PySCF table47de56dd165149bedb1a3bd5a1eef1a93139b889; L -0.196853000000 U -0.196852638265 Ha, scalar ccECP no CPP/SOC, all angular channels.
branch: research-index
effort: unknown
kind: check
core_hours: author113s + independent69.55s one CPU each
gain: both endpoints gain, width3.41e-10 Ha 1060.8x narrower, unique bin NONWIN
date: 2026-12-31
control: old3100/6200 and failed row5671 exact replay, original shift fixed
comparison: all198400 cell and both channel pivot exact independent replay, q exact full upper
retry: width PASS unique midpoint NONWIN; distinct future target
outcome: helped
evidence: exact
evaluator: full continuum radial Schur LDL with Neumann tail and fixed PL upper
artifacts: research/certified-Li-ccECP-FP32-fine-Schur/README.md
commit: immutable compact author reproducible archive and transcribed independent full audit
pr: none
---

# Compact reproducible Li ccECP 32× proof package

This package derives from the immutable full author archive, not a new numerical proposal. All original small inputs, exact source/code, prelock and final manifests, old proof controls, frozen q, result receipts, runtime log and original failed launch receipt are retained byte-for-byte. Independent final audit transcript is separately marked as transcribed read-only receipt; independent executable was not exported. The exact full author archive remains separately preserved with SHA256:

`490becfe6f8aa6d77cd6c8b3ca1ed707c489362efd312e24567ecd598b73eab5  Li_ccECP_FP32_fine_Schur_author.tar.gz`

Full author FINAL.sha256 SHA256 `df6db926e10a0cefbebb1838f32fa44da849d6c1988cc0fe58119b31ab0775ec`; original PRELOCK SHA256 `8fac757a204b1db1a9f8468ea0f0d9477f824b191fa10bc88096b7649df7ef9f`. The full archive is ~24 MiB compressed and can be retained in a private Library file, with this compact independently reproducible package in a public repository if authorized. The compact package does not require access to that private archive to check any proof claim.

## Exact proof and material verdict
Literal QMBL Atom/Li_q0_s1_none_ccecp, full scalar PySCF ccECP, no extra CPP/SOC, one active electron Nup1 Ndn0. Exact physical bracket:
**[-0.196852840692, -0.196852840351] Ha**, width 3.41×10⁻¹⁰ Ha, 1060.806× narrower than earlier 3.61735×10⁻⁷ Ha.
Width gate PASS, unique binary32 gate **NONWIN**, not a failed proof. Exact midpoint -26421141/134217728 is inside. Full l0/l1 positivity, l≥1 monotone centrifugal, Neumann exterior, exact explicit PL upper and all frozen bisection search decisions confirmed. No failed search threshold is an energy upper. Do not label FP32 merely because interval width is small.

## What must remain public/reproducible
- `inputs/source.json`, `inputs/ccECP.dat`: literal official source Git c93ffd76a1e568fad24e16663a9b10374efadeb4, standard full ccECP table47de56dd165149bedb1a3bd5a1eef1a93139b889. `inputs/ecp.tar.gz`: archived earlier coefficient context Git8c3f33ac30944577dda86bdfa45dd2248fbecb69, both PySCF copies. Other audited predecessor files under inputs byte-exact; old exact q, old controls/rows and source bindings included, no external download required.
- `math.js`, `prepare.py`, `run.js`: original exact code and proposal algorithm frozen before candidate. `Q.json`: exact 198401-entry integer q, original SHA b5acae4126372a0b1bac8b0c6a1bbf63d8c59ea384165ad845a1717c1dc2a86c; include this rather than relying on cross-platform binary64 proposal reproducibility.
- `FINAL.sha256`, `PRELOCK.sha256`, `RESULT.json`, `PROPOSAL.json`, `THRESHOLDS.json`, `OLD_REPLAY.json`, `PILOT.json`, `RUN.log`, `RESULT.md`: exact source/q/row/receipt bindings, including old proof and full final/pilot hashes, all failure rows and min positive pivots, exact norm/H, actual energy endpoints, fixed methodology and resource evidence. `PEER_TRANSCRIPT.md` records independently replayed source and positive pivot hashes.
- Only the five large raw text receipts are omitted. The original exact count/byte/SHA bindings are retained; restoring them is deterministic exact integer arithmetic, no optimizer or approximation. These files are independently re-created below.

## Restore or verify directly (Linux, Node v24.24.0 tested)
Extract compact archive and cd to package directory. Optional `sha256sum -c COMPACT.sha256` checks all included files. `sha256sum -c PRELOCK.sha256` checks original prelock. The original FINAL manifest includes the five omitted files, so running `sha256sum -c FINAL.sha256` before restoring them normally reports just those missing files; do not interpret this as a mutated source.

Run `node --max-old-space-size=512 replay_frozen.js` for no-output-file archival replay (1CPU, 2GiB AS, under20min on prior environment). No numerical optimization, no regeneration of q: exact stored q only. It authenticates all original included files against original final manifest; checks literal Git source/table/archive copies; replays both old mesh proof controls; exactly reconstructs and checks SHA/byte counts for the five omitted raw files; replays all frozen threshold decisions and full l0/l1 pivots, exact N/H and physical U and unique-bin arithmetic. The prefix diagnostic replay is receipt reconstruction only, not physical evidence. It prints the actual exact final proof PASS and rounding-gate NONWIN.
 
Run `node --max-old-space-size=512 replay_frozen.js --restore` to additionally write all five original raw receipt files byte-for-byte. Requires ~60 MiB free disk for omitted files, plus memory. Each file is written to a separate .restoring temporary path then atomically named after its original SHA matches. Then `sha256sum -c FINAL.sha256` must pass all original entries. Restored files are:
- CELLS.tsv: 198400 rows, 44916129 bytes, SHA3a14ff78cc2bd1990e3702ea89857ef350911f9a0a18958947846cf103a6c2fc.
- FINAL_PIVOTS.tsv: 198400 rows, 7027195 bytes, SHAaf89a4674f27437494d92338b001d273f66c1d792cdac913ff239a1661b4158d.
- L1_PIVOTS.tsv: 198400 rows, 7027195 bytes, SHA923ae2d89fe2a0e17ac5496f998da3f0f8946ae9cac1242729132e555c788e9f.
- PILOT_CELLS.tsv: 4096 rows, 937262 bytes, SHAb9a8b66fc38d58b5f95c22bb607887288d39de8fa9b88ad117cd428dbd918e6b.
- PILOT_PIVOTS.tsv: 4096 rows,147452 bytes, SHA9e0dc9246edd84db8a4408db7c498e7a8f88270aabbc8a77a26228b4139d79cf.

Original `run.js` is provided for historical provenance; its numerical proposal stage is unnecessary to independently verify the rigorous proof and should not be used to create a new candidate or alter the archived q. The separate exact archival checker only reproduces the frozen proof. Alternate independent arithmetic may be used for independent mathematical validation of the same witness. No new experiment or external writes occurred in this archival staging.

# FCC229 uploaded states: independent fixed-input logψ audit FULL PASS

Five fully polarized FCC 229-electron states (rs100/30/40/60/80), all exact public fork inputs from 9c3b75e7d213e26101b8e06da976fe14f2fa0c11. Independent NumPy evaluator uses direct 13-image FCC minimum, integer reciprocal shells, direct coefficient-power radial polynomial, complex density, real ordered cosine/sine determinant. It never imports supplied state.py. 80 original stored rows; each state separately tests one same-spin exchange and four lattice translations, 25 transformations total. All signs/phase and log-amplitude gates passed; no observed nearest/cutoff ties. Generic unrelated 351 geometry, one source tie-defect and four phase checks passed. No absolute energy or local kinetic calculation, sampler, optimization, official verification or record.

| State | Stored rows | Max absolute log-amplitude discrepancy | Transform controls |
|---|---:|---:|---:|
| Q061 rs100 |16|4.547473508864641e−12|5/5|
| Q062 rs30 |16|2.0463630789890885e−12|5/5|
| Q063 rs40 |16|2.2737367544323206e−12|5/5|
| Q065 rs60 |16|3.637978807091713e−12|5/5|
| Q067 rs80 |16|5.4569682106375694e−12|5/5|

Fixed tolerance 1e−8, sign must match, minimum reciprocal condition .003023555083246189, maximum transform error 9.094947017729282e−13, max recorded reference-phase residual0. Native0, 20.618843s, 42,980KiB HWM, one CPU and one BLAS thread, actual AS1GiB, output footprint56,653B; exact prelock/auth/final verified independently. Actual run one-shot. Separate independent final review cb5cd812c4e1c68072afc9a6e181a8a9603bbd9716ea2036eb17704bfe0098b1; public review omits private tool identifiers only. Original final manifest 4878bbfc8a4dfde56d6cd23905d3430c5377cdc80e143c755f61d9f518ae1551, original result f5eb390bdd511dac8d4f9a958fb17a6c74453e26e103ffeadbb9f4b63990b0fd.

## Source-specific edge case and decision

In supplied source, if two smallest absolute centered-cube coordinates equal, its strict >minimum test can select one half shift (not an FCC lattice translation). Unrelated (.4,.2,.2) fixture gives actual FCC nearest squared .14 versus defective-map .09 (active cutoff .125). Independent checker refused any potentially active ambiguity; none occurred on tested inputs. **Do not infer absence in production samples or correctness for local derivatives.** A future new state should use a robust valid-lattice nearest-image selection; do not push into queued PRs and reset measurement. Q067 already submitted as #700; four other candidates remain pending independent sampled energy verification and owner handoff/feasible compute.

[Evidence archive](uploaded-logpsi-audit.tar.gz) 18,677B SHA256 16171da916f82f0d1b8c21aa894ca570c78c7df6041bc81b1cdd7948f5675415. Extract to empty directory, check PUBLIC.sha256. Original FINAL manifest preserved; runtime library path basename-only redaction documented, all scientific rows identical to native output. The uploaded ZIP itself is not republished; reproducible checker binds its exact SHA and public state pins. No private external-source attachment shared. 

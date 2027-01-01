# Bose coherent pair join: O1 resource-only actual compiler stop

Separate transport-only reservation f0c53370fd092f13bfba45226bb6f2b91444d599. The previous startup failure was corrected before this run by exact known alias and resolved compiler version strings. Exact compiler bytes, fixed scientific design, and original hard caps unchanged.

## Actual outcome

- A -O1 compile exit1, 6.952s, child HWM229027840 B, sampled complete PGID peak231256064 B, observed cc1plus child; stderr: cc1plus: out of memory allocating 65536 bytes after a total of 8237056 bytes. Hard AS256 MiB. No A generic executed.
- B fresh -O2 compile exit0 14.146s, child HWM225824768 B, PGID sampled peak228237312 B, cc1plus/as/collect2/ld descendants observed. Unrelated generic exit0 .519s, child HWM34729984 B, sampled PGID peak49528832 B; all23 expected positive/negative controls matched. Fixed shape16315 masks, 155094 supported hops and89609 supported raise visits; per-edge/site census complete. New timings ZDK .0401645s, R8 .0139215s, global .0594621s, pair .0970077s, passes B capacity. No reuse of old B timing.
- Both under the same original absolute 600s clock; actual PGID parent/child smoke PASS and process group scan, successful build descendants and separate actual checker observed, no remaining active members. Sampled peak is not a hard cgroup measure. Hard AS, sampled group RSS, wait4 child HWM all distinct.
- Two-lane gate cannot pass. No target authorization, q chunk access, physical candidate, energy or lower/upper change. Preserve the earlier -O2 compilation and O1 version-label startup stops separately. No fallback, retry, retiming, or physics nonwin claim. A lower-memory exact source architecture would be a separate prospective task, not current authorization.

## Evidence

Concatenate ordered archive parts 00–03. Combined 215260B SHA256 ec5f267dc2dbfcc1ade4b0c5bbb634fe53732b62829fba9e3960153e0d744fe6. Part hashes:
- 00 acd3d06c2689091f688a65daed8ca3c55e749a1cdab676ca411fff3a31567384
- 01 0f249b8edb6168c4a7cad57bcffd45181a330355481324d7a9a4e2df3cb45342
- 02 790f79741fb78e6b1436b79192a3eaa04f801a42d3fede2d68c63f3f2ced98c4
- 03 3c68b50239060edacbad17d662e1838d662ba6b4e30a52d16a40478f4b932c02

After extracting verify `(cd A && sha256sum -c GENERIC-FINAL.sha256)` and similarly B. Exact staged sources, static reviews, full generic and compile receipts, version and process-group smoke, prelocks, original root launchers. No donor chunk or target output included.

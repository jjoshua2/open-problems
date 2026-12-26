# Mandatory runnable U20 pressure checker erratum

Original immutable packet e52c8221d11dd52c8a1d7e38ecef9f52af281bb4 includes pressureU20.js blob 91ce50ae2822e1c3f8b572ed63c25841c4b172e4 with stale Node CLI footer invoking undefined pressureU85(rr,f) and omitting anchor. The hosted pressureU20(rows,full,anchor) function was valid and independently audited. Replace only its CLI footer with pressureU20-fixed.js, preserving pre-footer arithmetic bytes exactly. CLI usage:

node pressureU20-fixed.js pressure-cli-input-new.json new-full.json -154145403193/500000000000
node pressureU20-fixed.js pressure-cli-input-old.json old-full.json -518936507/1953125000

new-full.json from prior full certifier replacing only U20 upper; old-full.json prior full output (71c3c9f01...); full is retained for API compatibility and unused by pressure calculation. Both input files contain the original pre-pressure direct cross rows, including extra temperatures in original order. The two specified exact anchors are explicitly accepted, and unknown anchor/argument count fails closed.

No VM or Node shell was permitted. Executed the corrected actual CLI branch in hosted JS with mocked Node fs/process/console (require.main===module), passed both invocations with 22+22 rows and exact full JSON equality to old frozen pressure-new and pressure-matched-old; invalid anchor rejected. This is a CLI-path execution, not a claim of an external Node process replay. All 44 numerical/metadata pressure artifacts unchanged; all other files, proofs and results in original manifest unchanged. Preserve original artifact and this mandatory erratum for independent review/registration. No phase or new energy claim.
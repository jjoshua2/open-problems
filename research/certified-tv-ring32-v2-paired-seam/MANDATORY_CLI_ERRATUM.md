# Mandatory ring32 V2 matching-transfer CLI correction

Original immutable author1e182b11b1f5f1e2ace60521c6d57182e0b8f047 has matching-transfer.js 6a3620fcc18a55df8f9872a5c5774eb634c16057 with inherited stale Node footer calling matching(D) without explicit Uin/Lin. Hosted function and all arithmetic were independently valid. Corrected matching-transfer-fixed.js changes only footer; pre-footer function bytes identical.

Standalone invocation with exact original frozen input blob90014b562afc68369457309c11a14dd45142b7e2 (save as ORIGINAL_INPUT.json):
node matching-transfer-fixed.js ORIGINAL_INPUT.json
node matching-transfer-fixed.js ORIGINAL_INPUT.json old named
node matching-transfer-fixed.js ORIGINAL_INPUT.json new named
node matching-transfer-fixed.js ORIGINAL_INPUT.json old extra
node matching-transfer-fixed.js ORIGINAL_INPUT.json new extra

Default new named; fixed exact anchors are embedded from source historical same geometry, current L1/L2/L4, fixed U1 Slater and U4 checker, only old/new exact V2 upper chosen. Exact original input free lower, dimension entropy and named grid shape must match; no arbitrary anchor override. Unknown mode/grid, missing/excess args and malformed input rejected. CLI deliberately outputs 14 named V2 or 8 extra V2 rows, matching frozen transfer only. 

Hosted actual require.main===module path executed with injected fs/process/console for all four combinations and default; all44 named/extra old/new exact output rows identical to archived 415747999dccbe83951650a28ec7641239bd5375, default14 identical, six malformed argument/input tests reject. No external Node process or VM used. Original immutable proof, physical rows and numerical results preserved. Mandatory correction prominent on archival; no other change.
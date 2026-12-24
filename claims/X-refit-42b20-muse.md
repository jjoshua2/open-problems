---
item: X-refit-42b20-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T12:35Z
branch: muse-heg2d-refit-42b20-20261224
---

**Plan:** Target-cell SR refit of HEG2D/square_42_P_21_21_20 (upstream PR #48, claimed -46314.99 +- 8.5 uHa/e; patunz SJB + refit spin-3body + gated angular, Claude upgrade of Grok entrant; Q-04 full verifier -46310.82 +- 1.21). Reuse own 58b20 capped machinery adapted to N=42 (21+21, rs20): per-electron cap 0.5*tanh(w/0.5), spin plane-wave ps, extra 3-body widths 0.8/4.5 rs, 130 params, SR rounds on direct samples. Seeds compared as data only: 58b20 refitted params and PR #48 params mapped into layout (ps/c3ext zero). Own code only; cloned repo code not run. Searched FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text (crowding-term, refit-frozen-entries-with-the-gated-block, angular-neighbor-features-2d); library/lib.py not run (cloned-code execution risk), INDEX text search replicated and disclosed. No X-refit-42b20 claim existed; Q-04-42b20 verifier claim is done and does not conflict.

**Gate (pre-registered):** Update PR #48 in place ONLY if fresh direct candidate energy (not used for fitting, chain SE, R-hat/stuck disclosed) is below #48 claimed -46314.99 uHa/e by >2-3 combined SE, compression/crowded-start/squeeze pass, JAX vs C kernel parity, export clean (tanh only, no asinh/erf), .npz checkpoint pinned by URL+sha256, metadata date matches folder, agents.json entry if needed, CI validate pass, disclose Muse Spark preparation + seed architecture origin, no full verifier run if not run. If gate fails: PR untouched, log inconclusive/failed honestly with retry lever.

**Outcome words:** inconclusive = measured inside error bars/below gate; unresolved = not measured/blocked; failed = resolved negative.

**Done 2026-12-24:** helped, PR #48 updated in place CI pass. See log/2026-12-24-X-refit-42b20-MUSE.md.

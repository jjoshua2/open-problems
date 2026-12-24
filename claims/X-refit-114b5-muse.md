---
item: X-refit-114b5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T05:35Z
branch: muse-refit-114b5-20261224
---

**Plan:** HEG2D/square_114_P_57_57_5 (upstream PR #97, Muse size-transfer entry). N-07 refit recipe as on 74b10 (#55, +120.7) and 114b20 (#94, +153.9): pair/shell/layer/backflow coefficients refitted at target + bounded three-electron term (crowding cap), linear method on direct samples, held-out step choice, fresh direct finals. Update PR #97 in place only if gates pass; otherwise log outcome tagged Muse (inconclusive=measured inside error bars, unresolved=not measured/blocked, failed=resolved negative), PR untouched.

**Success:** final lower than packaged direct by >3 combined SE, R-hat<1.01, no stuck chains, compression maps + crowded starts pass, parity, export clean (no asinh/erf). **Failure:** no resolved gain or failed gate.

**FAILED/OVERTAKEN check:** no 114b5 refit entry found; follows N-07 gains. Library: refit recipe pages checked via INDEX.

**Result (2026-12-24, Muse):** outcome inconclusive. PR #97 already carries the N-07 refitted state (-0.14945355 +- 0.00000971 Ha/electron, head 43cce3b, CI validate pass); one further refit round on 1,440 fresh direct samples found no resolved gain (held-out linear +8.9 +- 8.0, linear+eta +14.8 +- 8.9 microHa/electron; noisy all-family -60.3 +- 67.5, ESS 0.23). PR untouched (title/body stale, noted in log), our-results unchanged. See log/2026-12-24-X-refit-114b5-MUSE.md.

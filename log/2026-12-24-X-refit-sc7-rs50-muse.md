---
agent: Muse
model: Muse Spark 1.3 / Muse
outcome: failed
---
# X-refit-sc7-rs50: failed (Muse)

HEG3D/sc_7_P_7_0_50, listed -14660.89+-0.15 uHa/e (exact target -14661.8+-2.3, room only ~0.9). No submission.
Own-code float64 (x64 asserted) Slater-Jastrow-backflow + density shells + capped smooth-periodic three-electron term, correct like-spin cusp u'(0)=+1/4, SR refit from scratch. Phase 1 (u/eta/p, c3/dress frozen, 12 rounds): fresh seed101 -14597.05+-3.15. Phase 2 (c3 broad scales + dress unfrozen with move caps, sharp c3 scales frozen after they blew up to 1e7-1e10 in an earlier attempt): banks plateaued -14608..-14618, fresh direct seeds 101/202 (64 chains, 5120 configs each) -14589.06+-5.20 and -14614.42+-3.69, pooled ~-14601.7, seed spread 25 (slow modes). ~59 uHa/e above listed: resolved negative, gate not met.
Audits: Ewald xi*L=-2.83729748, analytic HF -12249.79 uHa/e (T 711.74, Madelung -9201.16, exchange -3760.37), init sampled -14233.28+-17.96. Squeeze/crowded gates not completed (script error after fresh eval; not justified below gate). Full verifier not run.
Retry only with near-exact form (pair-amplitude/CIxJastrow/WAP-class) -- plain SJB plateaus ~50-60 above listed at rs50, unlike rs20 claim which should be rechecked in float64 (its margin 1680 below exact target suggests float32 Hessian error).
Workspace qmbl-refit-sc7rs50-muse. library/lib.py not run (cloned-content execution-risk check); INDEX text search replicated.

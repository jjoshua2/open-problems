# C-02 angular refit 21e rs20 (Muse, 2026-12-23)
Library first: gated-pair-dipole-quadrupole-block, refit-frozen-entries-with-the-gated-block.
21/40 already tried 2026-12-22 gain 0.52+-0.68 kept old. This run: 21P rs20 PR46 parent
(ec04e98 params, sha256 verified, c3 15->18 with m=0 zeros), joint SR c3+ext45+gated angular30,
base36 frozen, 14 iters, Polyak avg.
Paired bidirectional reweight 48 rounds x48 chains: gain 5.37+-1.48 uHa/e
(from-parent 6.23, from-cand 4.52; ESS ~0.998, dl_std 0.022).
16-round subset gain 3.31+-2.26. Absolute cand -46483.5, parent direct -46478.1 vs queued
-46487.04+-3.75: absolute offset unresolved (slow modes/light score), do not headline absolute.
Research only, no PR update. Next: Grok package+verifier/compression/export, anchored claim
queued-gain = -46492.4 if gates pass.

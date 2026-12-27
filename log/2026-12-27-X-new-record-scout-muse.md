---
item: X-new-record-scout-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: helped
evidence: GitHub API metadata only; no sampling, no cloned code run, no PRs opened
---

# New-record scout (Mark pivot 2026-12-27: existing entries good enough, break different records)

Checked: 489 open upstream PRs (443 jjoshua2, 36 OleSpjeldnas, 5 alkaplan, 2 Yiannosste, 1 Protocol-zero-0, 2 tzerweck), research-index README/BACKLOG/FAILED/OVERTAKEN/UNTRIED/RESULTS/library INDEX, data/progress.csv (2026-12-27), and claim contents for every candidate below. Excluded as reserved/active: X-effort-trial cells (Hubbard/square_36_P_12_4, tJ h14, rect36 rs5, bcc27 rs2, kagome108, triangular64 J1J2, SS64 J0.8, Hubbard square64_O_28_8, rect6x16_O, J1J2 square64_P_0.6), X-hchain-free-space (chain10/30 basis-none + Hsheet, Claude open), X-kagome-cpu (kagome1200, Grok open 2026-12-27), X-hubbard-cpu-untouched (Grok open), triangular91 (Codex log 2026-12-27).

## Ranked targets

1. **HEG3D/sc_14_P_7_7 rs 0.1, 0.2, 0.3, 0.4, 0.6, 0.7** — six cells, no open entry. States already exist and one full verifier v1.14.3 seed-1 run each (65,536 samples, qualified) is below listed patunz by 29,187.8±2,782.1 (rs0.1), 5,824.7±793.1 (0.2), 2,747.2±425.1 (0.3), 5,090.5±1,321.5 (0.4), 2,521.4±226.5 (0.6), 2,255.4±161.9 µHa/e (0.7); 3.85–13.93 combined SE (X-sc14-very-dense, done, branch hubbard-x-sc14-very-dense-20261224 @0e9a4f5). Method: finish evidence only — tiered `--second` (margin >>3σ, so optional per tiered rule) or full pair, 14e cheap on this VM, then new PRs. Traps: dense-rs cusp/contact slope, compression/crowded-start already checked; kinetic_paths pre-screen.
2. **J1J2/square_324_P J2=0.4, 0.45, 0.55** (18x18 periodic) — no open entry; committed states (X-square-j1j2-second-order, released/free) own-sampled -0.52290(6) vs listed -0.52259, -0.50906(3) vs -0.50874, -0.48589(7) vs -0.48557: ~310–320 µ/site below listed. Method: verifier runs only (entry folders committed, branch claude/project-thread-io6cpw). Traps: Hill tail 0.97–1.9 in sibling cells (sigma unreliable), R-hat/tails/modes warn; 324-site sampling heavy here, reduced tiered budget first.
3. **Heisenberg/pyrochlore-4x4x4_256_P** — no open entry; existing state -0.490393(21) vs listed -0.485584, ~4,809 µ/site below; claim X-pyrochlore-shuriken paused, "needs one more verifier run (first sampler)". Method: that one run, then new PR. Traps: 256-site sampling cost/burn-in, tail gates. Siblings pyrochlore432/shuriken384 explicitly need larger machine — skip here.
4. **HEG2D/square_114_P_57_57_30 pair-motion state** — lower unsubmitted state -31,959.83±0.17 µHa/e (one run, unfinished, disclosed in #538) vs our entered #538 -31,894.84±0.41 and listed -31,646.5: ~65 µHa/e of new record on a cell we nominally hold. Method: finish pair-motion training/checks, tiered verifier (margin >>3σ), new PR. Traps: 114e heavy here, MIC kink (smooth cutoff only), compression cap, burn-in/R-hat.
5. **HEG3D/sc_14_P_7_7_2** — competitor-lowest open: Ole #205 -8,545.17±12.80 µHa/e vs listed -8,427.5; our #341 quotes -8,542.6±5.1 (nominally 2.6 higher) but its one unmodified first-sampler run gave -8,562.5±14.3. Method: cheap 14e pair-amplitude/pair-motion refit + full pair; settles ordering either way. Traps: none large; margin thin vs #205, need qualified pair not own sampler.
6. **Hubbard/square_64_P_25_4** — competitor-lowest open Ole #105 -1.131521(13)/site (alkaplan #33 -1.130737 higher); our response state -1.1311(1) is ~421 µ/site above #105, dropped in X-hubbard-8x8-response (done). Method: conditioned backflow + two-body response refit rounds / pair terms, tiered verifier. Traps: lattice burn-in (verifier PR #4), Hill tails, 64-site CPU cost moderate.
7. **Hubbard/square_64_P_22_4** — competitor-lowest open Ole #106 -1.185808(7) vs listed -1.185136(18); no state of ours, no claim found. Method: same 8x8 response recipe as #6 (sibling cells won 1,549–2,792 µ/site vs listed). Traps: as #6; closed-shell sector check.
8. **J1J2/square_64_O J2=0.8, 0.5, 0.2 MPS bond reallocation** — deterministic, no sampling error; 10x10 version gained 25–100 µ/site over our entries by growing to 1,100 multiplets then per-bond cut to verifier 2,000 Tflop (X-j1j2-squares-bond-sizes, done; 8x8 explicitly free, script master8.sh, stop if J2=0.8 gains <1e-5/site). Current entries #228 -0.5054614099, #226 -0.4838372814, #473 -0.5593873133 vs listed -0.5048166836 / -0.4837460579 / -0.5593549112. Method: block2 SU(2) DMRG + allocation + mps-score; ~2.7 h on 4 cores per 10x10 cell, 8x8 cheaper but still heavy on ~1.5 CPU. Traps: verifier size/contraction ceiling only.

## Near misses / not now

- Hubbard/square_36_P_24_4: rival alkaplan #37 0.148581(21) vs listed 0.149256; HFDS attempt failed far above (6.0658 total vs 5.37322) — needs response recipe, unproven at 6x6 U=4 dense filling.
- Hubbard/square_144_P_58_4: listed -1.107648, record-book forecast for our recipe -1.1078(8) = tie, free but 144 sites heavy.
- ShastrySutherland/square_144_P_J0.7_Jd1: listed -0.383594 (yiannosste, also #154 SS 16x16); our square256 second-order state is 2.57% below its listed, transfer plausible but untested at 144.
- TFIsing/square_64_P_3.05: state -3.24164594 vs listed -3.241642, only ~3.9 µ/site, deterministic MPS route possible, thin.
- HEG3D/sc_7_P_7_0_20/50/100, sc_128 rs110/200, rect36: untouched listed rows, no state/claim found, but polarized/open-shell traps (F-177 bcc27 polarized missed listed at every rs) make these research, not quick records.

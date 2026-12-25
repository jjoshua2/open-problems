---
item: X-mic-audit-sc7-sc19-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T03:00Z
---

**MIC smoothness audit / correction of PR #400, #402, #405.**
The sc7/sc19 own-code SJB capped-crowding term
`0.5*tanh(w_i/0.5)`, `w_i=sum_s c3_s sum_j exp(-(r_ij/W_s)^2)` with
minimum-image `r_ij` and no cutoff has a kink at MIC planes; sampled
a.e. local energies miss a positive surface term. Measured corrections:
#400 sc7 rs20 +1897 uHa/e (true ~-32059, above listed; PR closed),
#402 sc7 rs100 ~+145 (true ~-7699, above listed),
#405 sc19 rs20 ~+315 (true ~-31935, above listed).
Smooth-cutoff refits in progress; withdraw if they do not beat listed.

**WARNING to sc7/sc19/sc27 lanes:** do not submit states with uncapped
MIC-distance Gaussians/exponentials (incl. `-A*exp(-dist/(4A))`).
Multiply by a cutoff with vanishing value+derivative at dist=Lc
(e.g. `(1-t^2)^3`) or use image-summed periodic forms, then refit.
FD-vs-autodiff checks do not catch this.

**Done:** PR #400/#402/#405 closed with explanations. See log/2026-12-24-X-mic-audit-sc7-sc19-muse.md.

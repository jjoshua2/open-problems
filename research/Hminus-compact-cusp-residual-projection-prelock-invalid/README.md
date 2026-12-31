# Compact H− residual projection: source-prelock INVALID, no target calculation

**Outcome:** the independently reviewed prospective physics design was valid, but the independent implementation's frozen nuclear-cusp control failed before any target numerical work. Both lanes stopped under the preregistered fail-closed rule. This is neither a physical nonwin nor a successful certificate. No candidate, no energy measurement, no matrix or pilot, no new molecular/angular-order claim or QMBL entry.

[Reservation 14477556](https://github.com/jjoshua2/open-problems/blob/1447755645868804c4912ae63467fc3de440f544/claims/X-Hminus-compact-cusp-residual-projection.md), fixed design revision SHA256 ce445eed52b2885afb46c74f4b20c00e67a13cf6eda910f2566b9b644a9a0989, independent revision manifest eed76e04591ee31e8ad2bf9bf25b41c796d886977458be0785a6e8521a714161. Coordinates, fixed 58-direction span, resource thresholds, prior H− archive and new preregistered gates remain unchanged. Original independent H− energy-only NONWIN stays [here](https://github.com/jjoshua2/open-problems/blob/38e28cd075929d8ae3f352027a8105283f3618b3/research/Hminus-angular-LiH-ionic-transfer-nonwin/README.md).

## What failed

For the designed positive diffuse function g0(r)=exp(−κr)+2(1−κ)exp(−3r/2), κ=15/64, spherical electron-nucleus cusp is a linear condition on the **sum**. At r=0, g0'(0)+g0(0)=(1−κ)+2(1−κ)(1−3/2)=0. The independent frozen control checked nuclear cusps separately per exponential rate pair, erroneously rejecting valid cancellation across the coalescent-electron exponents. This is an implementation/control defect, not a counterexample to the mathematical cusp condition or a finding about the old wavefunction.

The separate corrected control would aggregate (∂_ri+1−a_i)P over all exponents of the coalescing radius, keyed by unchanged spectator exponent and radial/u polynomial indices, then check exact zero. Keep electron-electron cusp checks separate. Include a generic positive g0 and a one-coefficient perturbed negative control before source freeze. This is only a prospective correction: not executed, no retry or repaired candidate in this claim.

## Actual terminal receipts

- Peer fresh CPU7, hard start 23:31:30 UTC, stopped around 23:33:31 with exit 1 after ~0.457s symbolic execution (setup time included in hard timer). Original local partial clone failed because promised Git objects were missing, replaced with clean dedicated sparse checkout; both receipts preserved. Source-prelock SHA256 9eb67c5dd33f005a6172becfb44daeecc2fd07f72abe452c764d4a3407963645; terminal manifest SHA256 13c6c633e227cafe5cdc1f7d65de603e263a477d99d55dbaf1ebe75e4884f9e6. No old-q numerical replay, pilot, matrix, or candidate.
- Author fresh CPU6, exact prior FINAL authenticated, generic Z=2 product controls only. Root stopped current execution immediately after peer failure; actual interrupted command exit 130, terminal inspection 23:34:11 UTC. No completed author common-control, old H− numerical replay, new direction construction, basis/pilot prelock, target matrix, solver or candidate. Source PRELOCK SHA256 58ebd09de86fc63ff10e9f28ae67606b5c4ecf9a22185090c6c19f17a61b3832; terminal FINAL SHA256 6ab9c46cbea6ce57525277a5a054c6ab779dcdedb7e65c048a44aae48a20ad24. Separate observed STOP_RECEIPT retained, normal shell exit file truthfully absent.

## Lossless archives

Author full archive [Hminus_compact_residual_author.INVALID.tar.gz](Hminus_compact_residual_author.INVALID.tar.gz) 118,064 bytes, SHA256 86b1690be73111fdbdc19ea046ed18c94a34d1a48a1be8c8f6de557c682bb145. Extracted copy verified byte-identical with full manifests.

Peer full terminal archive SHA256 c476664250c1e111a9de377b17eeb232f134abe0be75dcc7be1d06cdf29fe0e0. Three ordered parts and receipts in `peer/`; archive reconstruction verified all 42 original terminal manifest entries and byte-identical reassembled stream.
```sh
cd peer
sha256sum -c PARTS.sha256
cat peer-terminal.part-* > peer-terminal.tar.zst
sha256sum peer-terminal.tar.zst
mkdir restored
tar --zstd -xf peer-terminal.tar.zst -C restored
(cd restored && sha256sum -c TERMINAL.sha256)
```
Compare combined hash to the value above. Original source, exact exception, prelock, pinned design/reviews/inputs, clone receipts and terminal logs are preserved; no external target arithmetic or new bound.

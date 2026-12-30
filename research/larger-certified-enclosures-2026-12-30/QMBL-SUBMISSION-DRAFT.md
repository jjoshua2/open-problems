# Deterministic two-sided energy enclosures for three larger finite Holstein/Hubbard instances (not FP32)

Request for deterministic code-only re-evaluation under QMBL Rules §8.3 and appropriate catalogue classification. Following #82 and #83, we now have independently replayed rigorous two-sided energy enclosures for three larger existing finite instances. These are **not FP32-scale** and are not a claim of a competitive variational leaderboard record.

| Instance | Certified total E₀/t | Width (total t) | Approximate deterministic upper/site |
|---|---:|---:|---:|
| Holstein/chain_16_A_f8_w1_g1.5 | [−23.456, −22.557245919697] | 0.898754080303 | −1.40982787 |
| Hubbard/square_36_P_18_2 | [−41.849568, −41.1205055609] | 0.7290624391 | −1.14223627 |
| Hubbard/square_36_P_18_4 | [−31.791384, −30.0612883709] | 1.7300956291 | −0.83503579 |

The Holstein instance is spinless, 16 sites, 8 fermions, antiperiodic boundary, t=ω=1 and g=1.5. The Hubbard instances are spinful periodic 6×6, N↑=N↓=18, t=1, unshifted interaction U n↑n↓, U/t=2 and 4. Upper/site values above are informational approximations; the directed total endpoints and exact raw fractions in the receipts govern the certificates.

## Reproducible proof artifacts

Each link is pinned to an immutable commit, with author and separately implemented exact replay evidence, source, physical conventions, hashes and resource receipts.

- Holstein AP16: [lower: weighted six-window finite certificate](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Holstein-AP16-weighted-six-window-finite-lower/RESULT.md); [upper: joint interior residual correction](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Holstein-AP16-M7-joint-interior-rank34-energy-upper/RESULT.md).
- Hubbard P36 U2: [lower: local finite CAR/moment positivity and particle-hole certificate](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Hubbard-P36-half-U2-local-CAR-ext52-PH/RESULT.md); [upper: rational AF trial plus complete first residual](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Hubbard-P36-U2-AF-complete-one-residual-transfer-upper/RESULT.md).
- Hubbard P36 U4: [lower: matched local finite CAR/moment positivity and particle-hole certificate](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Hubbard-P36-U4-matched-ext52-PH/RESULT.md); [upper: fixed full first-residual-support coefficient refit](https://github.com/jjoshua2/open-problems/blob/f57fa8e5b63325a1bfb53697325fc08ef0745a09/research/certified-Hubbard-P36-U4-AF-CISD-fixed-support-coefficient-refit-upper/RESULT.md).

The Holstein lower certificate uses weighted finite oscillator windows with an explicit full-tail bound, while its upper is a full physical Rayleigh quotient including exact cross terms. Hubbard lower certificates use exact finite local CAR/PQG moment constraints, positivity and particle-hole identities, building on the framework credited to detochenko (Left to Solve #346726). Hubbard upper certificates use fixed rational AF-derived trial states, complete first residual or a restricted coefficient refit, and exact full physical Rayleigh quotients. These use conventional variational/Krylov ideas; no novelty claim is made for those methods. No new final-state variance is claimed for the two Hubbard upper bounds. The independent numerical proof replay is separate AI-assisted checking, not human peer review.

For context, the catalogue's nominal estimates (total t) for AP16 are VMC −22.656±0.0032 and GFMC −22.664±0.016; for P36 U2 AFQMC −41.457±0.005 and VMC −41.4216; for P36 U4 AFQMC −30.865±0.009 and VMC −30.7944. Those central estimates fall inside the enclosures but are not rigorous endpoints. Our upper bounds are weaker than the nominal estimates, so this is evidence for deterministic enclosures, not a claimed improvement over their central energies.

The bounded scale-up experiments stopped after the final independent replays. Both final Hubbard upper improvements passed their pre-registered material gates and missed stretch gates; the Holstein last joint refinement was a verified secondary improvement. Remaining interval widths are far above FP32, and no exact real equality, Monte Carlo uncertainty, ground phase identification or accepted leaderboard ranking is claimed. Please evaluate the certificates and advise on appropriate catalogue classification under §8.3. Code and receipts are linked rather than duplicated, and any repeated venue references should be attributed to the same proof hashes.
---
item: X-trained-hole-triples
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 4e1f189bd76e66d4620cf5cc055376880191c077
branch: research/trained-hole-triples
system: HEG2D/square_18_P_9_9_1, HEG2D/square_18_P_9_9_2, HEG3D/sc_14_P_7_7_1, Hubbard/square_64_P_25_8, HEG3D/sc_14_P_7_7_2
method: Fixed particle and hole resolved triples on the frozen trained wavefunction in a low momentum determinant subspace
prior: X-blind-triples-hole-paths, X-blind-triples-screened, X-three-electron-motion, X-dense-2d-gas, X-hubbard-8x8-response, X-sc14rs2-record-muse
baseline: Trained submitted checkpoints for upstream PRs 298, 299, 340, 421 and 602. Full hashes below.
status: done
claimed: 2026-12-30T01:56Z
change: Estimate pair amplitudes on separate pilot configurations of the frozen parent. Resolve complementary blocked paths and test the resulting low shell triples on held-out configurations with both signs.
gate: Match parent within four combined errors and require a paired reduction above 1e-7 per particle or site and 3 chain SE. Check overlap, tails, same support and prior best. Require an independent verifier pair and defensible gain against the strongest active result before submitting.
budget: Up to 65,536 sampled states per cell per screen. Five one-hour jobs plus retries for implementation or infrastructure, optional full pairs on qualifiers. Stop on checkpoint, sector or nonfinite failures.
---

**Overlap.** No matching live method in the claims after checking the prior gas runs, closed shells, Hubbard 8x8 response, frozen transfers, prior triples and effort trials. These five balanced closed shells have trained parent submissions. Keep all entry branches frozen. The 3D rs 2 parent uses the remeasurement #602. The lattice test uses the closed-shell 25+25 parent to avoid choosing an arbitrary Fermi sea inside a degenerate shell.

**Inputs.** Each row gives the open entry, source commit and checkpoint SHA-256.

- #298 HEG2D/square_18_P_9_9_1 `4180da403e38d32a2d2a9c30649a10b5dccf0e4c` `d4f4b6b98299c708789a7859408c9545859deba6959a9dd9d5b4880337cb50b6`
- #299 HEG2D/square_18_P_9_9_2 `70882605b72a728f454cab336043b096f0e08290` `12e55490af91b037a661db3f01f5a2a16faac102f305da1b7ad45669dbe6914b`
- #340 HEG3D/sc_14_P_7_7_1 `d9927d9dc12ebdfcc9641e33451fd595c547218d` `844701b8c3ccd702466de89074d8806ec8f1547340da26bb4a3103f7cbfabe61`
- #421 Hubbard/square_64_P_25_8 `8b17511536f6d3f80138b5914a6e3f09a008c558` `8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e`
- #602 HEG3D/sc_14_P_7_7_2 `86f37b39b871f983e31b547822f3f9068e1af0db` `b005222ff10dfb33fd5c28cef7d9dbc9be863af1072bf58e10371eef85f015ba`

**Plan.** Fixed full correction, component ablations and reverse sign. Keep the fit split separate from the score split. Retain small overlaps and noisy cases as diagnostics. No reuse of the previous projected energies as trained results. Archive both failed and successful attempts. GitHub-only refresh after local shell failed. Use the research fork on GitHub Actions, no upstream job or entry edits.

**2026-12-30T02:03Z.** [Sampling and Hubbard regression](https://github.com/jjoshua2/open-problems/actions/runs/52658880514) and [determinant projection](https://github.com/jjoshua2/open-problems/actions/runs/52659379520) use the pinned inputs. The 4×4 prediction passed in Python. Estimate the signed projection with the first third of chains only. Measure on the other two thirds. The [plan](https://github.com/jjoshua2/open-problems/blob/ddc6ea8c8b2b8eea58496c0570fae29db0b2bbeb/research/trained-hole-triples/score.json) fixes the low shells and overlap diagnostics.

**Additional robustness diagnostic.** A small free-sea overlap can make the signed projections unstable. Test a second implementation on the same five cells and chain split. Use the opposite-spin structure factor divided by twice the squared count of accessible pairs of momenta for each transfer as a leading estimate of a direct pair coefficient. Use the same occupied-path prescription. Project the connected component onto symmetric three-density products by least squares in the same free triples sector. Use the resulting multiplier at unit strength, and reverse its sign as a control. This is a distinct approximation with no parent energy fitting. No extra trained draws. Reuse is exploratory. Same energy gate, monitor independent-chain errors and leverage. No escalation without independent evidence.

**2026-12-30T02:05Z.** The five full replacements lost. For #299 connected only, 4.58 ± 48.35 microHa/e apparent gain had 58% leverage from one configuration. Freeze exactly that direction from run 52659379520 and measure again with 96 fresh chains, 48 burn blocks and 64 retained blocks, seed 490299. Keep the same threshold and diagnostic flags. Separately measure replacing only the scalar projection along the predicted triples vector, leaving all orthogonal components unchanged. Use the saved training projections from the same run, compare against the leading vector and reverse direction. This last check reuses the original held-out chains and is exploratory. Do not combine independent and selected samples.

**2026-12-30T02:08Z.** The signed scalar screen had two nominal positive changes under one standard error. Recheck both frozen directions once, with no new fits. For #299 use the same fresh 96 chains as the additive check (already seen for that check). For #602 use seed 490602 and 96 independent chains, same burn and length. The sign-reversed #602 arm is a control. No changes to gates. The additive #299 gain did not repeat.

**Closed.** [Decision and evidence](../log/2026-12-30-X-trained-hole-triples-Codex.md) · [All comparisons](../research/trained-hole-triples/comparison.csv). Five trained parents checked. No improvement passed. Both positive #299 point estimates reversed and the #602 reverse-sign control stayed inside one error on independent chains. No entry changes.

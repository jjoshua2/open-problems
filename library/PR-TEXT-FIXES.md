# Pull request texts that don't match their code or their paper

Found on 2026-12-23 while building the library. **None of these makes an entry invalid**: the leaderboard measures the state, not the text. Editing an open pull request is M's decision.

| Pull request | The text says | What the code or paper shows | Page |
|---|---|---|---|
| [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) | -0.6854 is the half-filled stripe with λ = 6 | in Table II that value is the 2/3-filled stripe, charge period 8. Half-filled is -0.6821 | [xu-2022](papers/xu-2022.md) |
| [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89), [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) | missing correlation is 0.1 to 0.3 hartree per atom | 0.008, 0.011, 0.016 and 0.039 at R = 1.0, 1.4, 1.8 and 2.8 | [motta-2017](papers/motta-2017.md) |
| [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158), [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) | layer strength p = 1.5 | text and code agree, but the rule used elsewhere gives 3.5 and 1.25. Possibly a leftover, worth a test (N-07) | [layer](formulas/packaged-motion-amplitude-layers.md) |
| [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134), [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) | a jointly optimized three-body Jastrow | all 60 three-body numbers are zero | [features](formulas/angular-neighbor-features-2d.md) |
| [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | includes higher-shell collective backflow | its 6 numbers are zero | [orbitals and flow](formulas/dressed-orbitals-and-shell-flow-3d.md) |
| [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19), [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21) | no backflow; 96759 and 166144 parameters | the polynomial backflow is present and nonzero. The counts include index tables | [neural Jastrow](formulas/neural-density-jastrow.md) |
| [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | a Fourier flow, infinitely smooth | six pair Gaussians, two continuous derivatives | [flow](formulas/four-step-gaussian-flow-backflow.md) |
| [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) | beats the best listed value | true, but a lower variational value is published and not listed | [drummond-2009-fermi-fluid](papers/drummond-2009-fermi-fluid.md) |

Rows on #42, #19 and #21 (parameter counts) rest on one reading. The others were checked twice.

**Done on 2026-12-23:** the entry files of #138, #90, #134, #139, #50, #19, #21 and #42 are corrected ([log](../log/2026-12-23-X-pr-corrections-Claude.md)). #158, #97 and #135 are still open and will be corrected with their better states. #89 was replaced on 2026-12-24 (head d4b612dd, [log](../log/2026-12-24-O-43-CLAUDE.md)). The descriptions on the GitHub pages were not edited.

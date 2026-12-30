# Periodic half-filled 4×4 Hubbard ED reference precision audit — December 30 UTC

This documentary clarification does not alter any proof witness, certified interval, lower/upper ledger, or historical experiment gate. It corrects interpretation of the earlier P16 U6 apparent discrepancy, linking the actual secondary source to the original literature. All four literal periodic geometries use P/P, 8+8, t=1, unshifted repulsion.

[Anderson et al., *The second-order reduced density matrix method and the two-dimensional Hubbard model* (2013), arXiv:1207.4847 §III Table 4](https://arxiv.org/html/1207.4847#S3.T4) reports total ALPS ED energies for the same periodic half-filled 4×4 singlet geometry. Our independently audited exact intervals round to the same printed totals.

| U/t | Original ED table total | Certified exact total interval |
|---:|---:|---|
| 2 | −18.0176 | [−18.017571824200,−18.017571724200] |
| 4 | −13.6219 | [−13.621854921162,−13.621854821162] |
| 6 | −10.5522 | [−10.552218091567,−10.552217991567] |
| 8 | −8.46888 | [−8.468875114196,−8.468875014196] |

[Liu & Zhang, arXiv:2612.11302, Table SII](https://arxiv.org/html/2612.11302) quotes −0.659513 per site for U=6, citing Anderson. The actual [QMBL U6 JSON](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Hubbard/square_16_P_8_6.json#L132-L156) labels that reference secondary, explicitly records that printed string, and stores −10.552208 total =16×−0.659513. Our rigorous total interval lies ~9.99 micro-t below the secondary stored number but is consistent with Anderson's reported four-decimal total. The certified per-site endpoints round to −0.659514 at six decimals. Do not interpret this as a new numerical ED discovery or beating the original publication; the specific discrepancy is in the secondary reference precision/transcription chain, not the original table at its stated precision. The exact reason the secondary quote differs from rounding the precise ED value is unestablished. Previous frozen solver and proof reports preserve original gates/observations. The four independent exact matrix-cone intervals provide stronger certified precision and a benchmark reference correction.

Proofs: [U2](../research/certified-Hubbard-P16-half-U2-cone-FP32/RESULT.md), [U4](../research/certified-Hubbard-P16-half-U4-cone-FP32/RESULT.md), [U6](../research/certified-Hubbard-P16-half-U6-cone-FP32/RESULT.md), [U8](../research/certified-Hubbard-P16-half-U8-cone-FP32/RESULT.md). U4 and U8 also match existing two-code [QMBL ED audit](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/f98923b811e2e8b76bb8ffd1bcebd13217828984/checks/README.md#hubbard-4x4-half-filling-ed-are-the-4x4-hubbard-ed-rows-at-half-filling-the-ground-state). No external submission or official leaderboard change.

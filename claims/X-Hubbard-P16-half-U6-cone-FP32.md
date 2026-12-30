---
item: X-Hubbard-P16-half-U6-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T12:40Z
branch: research-index
index_commit: fea46bb7afa0e236ce2e657de94f698165681dc1
system: Hubbard/square_16_P_8_6
method: fixed literal periodic P16 spin-reflection cone resolvent to identity, complete exact matrix residual and all-block PSD at U6
prior: P U2/U4 and PA U2/U4/U6/U8 independent exact cones; P U6 independently certified exact U
baseline: source372f1cb3c524e037476a6f87e48d8a1226704381 actual P4x4 fixed8+8 U6,t1 unshifted. L−10.63224t, U−10.552217991567t V≤4.62202029e−16 residual≤2.1499e−8. q SHA bd0a6811dae86a23a9ea5261e01b02a7fc9fda38de6a9f9f77821dd8ec4e1dfb. Printed ED−10.552208 is above exact valid U; cause unestablished. PH+48.
change: same actual P-specific independently certified 25 real symmetry/W matrix units from P U2/U4 (verify exact basis hash, source and geometry; no PA reuse). Fixed ell=−58.552218091567 attractive (U−48−1e-7); only frozen P U6 160-step recurrence ab109f93e3ec34ab2cdd54ada0a5c1a423d681beff2f4fda1c12dde4cb98d92ad1, fixed80-digit solve (T160−ell)c=√12870 e1, float64 coeffs and one159 matvec replay. One C dyadic2^-24 round ties away; full exact residual ||(A−ell)C−I||²<1 over actual P signed reps and actual visits; fixed all25 exact C SPD margin2^-10/factor2^-40, prelock arithmetic and actual counts. Stop first failed proof gate, no target/candidate/solver scan.
gate: C nonzero PSD and R=(A−ell)C positive by complete exact proofs; strict positive actual bipartite P ground G yields L−10.552218091567 and width1e−7 if independently verified. No exact lower from residual alone, no phase/official record or ED equality.
budget: 2CPU/30min/3GiB, preflight concurrent memory/overflow, no full dense matrix, no WSL/GPU. Independent audit required. No public edits.
---

Actual audit17bb5b4542d6cc77fb4198f83660df7f4131472971d6e5d35945117e17ef3ee4 clean. Frozen P U6 trial peer manifest7b3047771e294268a3d8af2c56c577dc8cd5cfc86a420c046a4ef10e27714b24. Archive exact U with claim. No scan.

**Done:** independent complete literal P U6 residual + all25 C exact PSD PASS [−10.552218091567,−10.552217991567] width1e−7, unique FP32. Entire interval below printed ED, cause unknown.

# States of the effort trial, prepared as entries

Best saved states of the timed runs (claim `X-effort-trial`) on three cells, with the verifier runs in `.github/workflows/effort-trial-verifier.yml`. Verifier 1.14.4 (commit d3af78f), CPU, at most 5.2 hours a run.

| folder | cell | state |
|---|---|---|
| `hubbard-8x8-open` | Hubbard/square_64_O_28_8 | `state.npz`: sum of two trained states with one Hamiltonian step; `state_without_step.npz`: the same without the step |
| `hubbard-6x16-open` | Hubbard/rectangular-6x16_96_O_42_8 | `state.npz`: striped backflow determinant with one Hamiltonian step; `state_plain.npz`: without the step |
| `gas-36-rs5-a`, `-b`, `-c` | HEG3D/rect-3x3x2_36_P_18_18_5 | three trained states |
| `gas-36-rs5-sum` | the same | sum of the three, slow in the verifier, not run |

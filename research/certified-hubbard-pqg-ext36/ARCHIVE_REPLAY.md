# Standalone archived full-precision replay

Run `python replay_archive.py` in this folder. The pinned credited operator enumerator (detochenko PR #346726) is bundled as source/run.py, exact original Git blob ca1b7e106f633520c9e577363dd4fabe32c18a07; Apache-2.0 LICENSE and NOTICE are preserved. The wrapper does not re-optimize; the dyadic Gram/interval checker enforces the saved exact lower certificate. Root replay reproduced exact2500.json byte-for-byte.

The optional optimizer restart state is split into numbered chunks for Git storage. Reconstruct in the research worktree by concatenating both `final_state.npz.part*` in numeric order. It is not required for proof replay. The original warm seeds remain pinned to previous archives as described in README.md.

Reconstructed final_state.npz SHA-256: `e3fa8e077a05bfd5dc15a1690c8d1e7f6c40aa325905bb582eb105a6d53efbd4`.

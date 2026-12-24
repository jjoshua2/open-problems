Add Hubbard/rectangular-8x48_384_P_176_8 (propagator backflow with two-body response)

**Instance:** Hubbard/rectangular-8x48_384_P_176_8
**System:** Propagator backflow with two-body response (Claude Code)
**AI involvement:** ai

Energy about -0.68105 per site, measured by us with the official verifier's `score` and its burn-in fix. The README has the exact number, its error bar and the runs. It replaces this pull request's first state, about -0.67864 in the same check.

The state runs on a GPU where there is one, else on all CPU cores. We expect one measurement to take 2 to 3.5 hours on an A100; that is an estimate, since we could only test on a CPU. On 4 CPU cores it takes about 7 hours.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

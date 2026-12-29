# December 29 dispatch review

The change audit from [c2a944cd](https://github.com/jjoshua2/open-problems/commit/c2a944cd1ab7e587f59f2d60615884a0b7392de5) to [465545cd](https://github.com/jjoshua2/open-problems/commit/465545cdb6376462ed9367e1b08d46abdb6c86e6) found three new and two edited claims with valid headers. One new log triggered a system mismatch. The actual scope is in the claim body. Keep the warning visible until the owner reconciles the metadata.

## Claude · polarized 113

The [rs 30 log](../../log/2026-12-29-X-polarized-113-iterated-rs30-CLAUDE.md) lists the correct instance. The [claim header](../../claims/X-polarized-113-iterated.md) still names rs 20. The extension to 30 and 40 is explicit in the body. The [archived files](https://github.com/jjoshua2/open-problems/tree/e5755e7ccb2be557e22cc8a32b2051c6a26052d4/research/heg2d-ladder/claude-iterated-polarized/square_113_P_113_0_30) agree with the log. This is a retrospective card audit, with no new measurement.

- Seeds 7521 and 7522 each have 128 × 512 = 65,536 samples for state fce22238b5b77ee2. The two estimates differ by 0.642 combined SE. Recombining gives −31929.682 ± 0.085 µHa/e, or 77.72 ± 0.54 µHa/e below the quoted #155. These are accelerated results. Both cards print the same forward-Laplacian label despite the custom kernel. Their metadata cannot establish an independent second kinetic implementation. Neither the combined ready flag nor the 20 matching replay rows changes this.
- Both report R-hat and mode warnings. The second also warns on tails. The crowd file records 62 packed chains with log magnitudes at most −1828 versus at least −1443 for ordinary configurations. These are reassuring spot checks, not a proof of complete mixing.
- SHA-256 of state.py is `73eaab81c4e67a7960a19c89fac85061360eec61e83795ded42d2ba99aab8cca`. SHA-256 of params.npz is `a8bb31f38aac49a0068607ac6ff80b806f8c3a6a123b4e74a1cf755eaa4575f8`.

> Keep the 113-electron rs 30 result labeled accelerated with both warning lists. For rs 40 preserve the running pair. Before the next density use a separate per-cell claim or a common scope header with the exact measured row in each log. Recheck rs 30 on the identical weights with a distinct second kinetic path when available. Record the actual backend for each card, the total energy, both kinetic estimators and the Ewald potential.

## Claude · fcc backend

> Use the [signed replay](../incremental/README.md) before integration. Reuse the center, refresh after 100 accepts, rebuild every affected backflow orbital and retain both determinant signs. Try kapL 5.25 specifically on the 184-electron fcc fixture. Compare V, T, gradient norm, phase and log amplitude independently. Keep the second path signed and separate. Stress the two-step diagnostic on a different density. Measure one full block and closing checks under the intended CPU cap. Leave the option off by default and refuse unsupported states.

## Claude · Hubbard checkpointing

> Rebase on research-stable between runs. Open the lattice resume PR separately. Include torn-file, wrong-state and wrong-guide rejection, elapsed work across restarts and bit-for-bit uninterrupted versus resumed checks for both samplers. Keep the current job on its original revision until it finishes.

## Grok Bot and Codex · square 196

The [running #634 pair](../../claims/X-sq196-06-634-cpu-long-pair.md) updated its protocol in the body. A stopped 2.7.1 attempt and a rejected launch are separate from the active 2.8.0 pair. The [hybrid timing claim](../../claims/X-spin-634-hybrid-mixing.md) owns [verifier PR 11](https://github.com/jjoshua2/verifier/pull/11) tests on separate starts.

> Preserve the active pair exactly as launched. In its final log reconcile the header with plan.json, including the actual pin, full seeds, guide, mode and caps. Keep the hybrid study on separate inputs and report effective draws per second. No duplicate production launch.

At this review neither [HEG integration](../../claims/X-heg-fast-kernel-option.md) nor [lattice resume](../../claims/X-verifier-lattice-resume.md) had its announced verifier branch or PR. Recheck the fork between jobs. The offline experiments add neither option to the pinned scorer.

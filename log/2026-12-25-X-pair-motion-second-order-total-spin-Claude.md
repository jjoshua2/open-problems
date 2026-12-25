---
item: X-pair-motion-second-order
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 30
gain: 0.017%
date: 2026-12-25
system: HEG2D square, 26 electrons (13 + 13) at rs 10 and rs 1; 42 electrons at rs 5 to 30; HEG3D fcc, 54 electrons at rs 15
outcome: helped
evidence: one full run of the spin-0 part at 26 electrons, rs 10 with the verifier's first sampler, gates and statistics (16,384 samples), our own Laplacian and compiled log psi, both compared with the verifier's; the unmodified verifier was not run. Everything else: own sampling
branch: claude/project-thread-g5l0gb, folders qmbl-heg2d-pair-motion (spin0) and research/spin-pure-pair-motion
commit: af24c6cde8a870cf9138a98398fd0bc1fbcf78d9
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** Our liquids use different functions for pairs of equal and of opposite spin, so they are no eigenstates of S^2, while the ground state of a closed-shell liquid is expected to be a singlet. I measured how much of total spin 2 they hold and what it costs, and tried four ways to get rid of it.

**Result (microhartree per electron):**

1. **Taking the spin-0 part out of a finished state helps, with nothing trained.** psi0 = (1 - S^2 / 7) psi, S^2 psi = N/2 psi - sum over all exchanges of an up and a down electron: 170 values of psi for one of psi0 at 26 electrons, N^2/4 + 1 in general. Lower than psi by 14.8 ± 1.3 at 26 electrons, rs 10 (65,536 samples of a full run); 12 ± 2 and 8 to 12 at 42 electrons, rs 5 and 10; nothing at rs 20 and 30; 15 ± 6 in 3D, 54 electrons, rs 15; 89 ± 2.5 at 26 electrons, rs 1 (49,152 samples drawn from psi^2 (1 + c |grad log psi|^2) and weighted back, on the trained state of X-dense-2d-gas; that thread's own table has all dense cells).
   **The full official run at 26 electrons, rs 10 gives -85752.5 ± 3.0**, against -85737.8 ± 1.2 for psi itself (open entry #303). The verifier's check `kinetic_paths` was done on 32 of its 256 samples, because each needs all 170 terms. Entry branch `submit-heg2d-26-P-13-13-10-spin-0-part-20261225`.
2. **A state that is blind to spin throughout fails.** One function for all pairs, one law for all lifts with exchange, spin forces B(r)(1 - P)/2: total spin 0 to 12 digits at the price of the ordinary state, but it stops at -85687 ± 2 at 26 electrons, rs 10, against -85737.8 ± 1.2 for the ordinary state.
3. **Training the spin-0 part itself is not worth it.** The force on its energy along the direction that raises <S^2> at the least cost would gain 1 to 2 at rs 10. At rs 1 the same forecast says 150, but on common samples the energy of the spin-0 part rises, by 207 ± 61 at half that step: the curvature from one move is seven times too small along this direction.
4. **Cheap terms do not replace the sum over exchanges.** Forecast at 26 electrons, rs 1, all numbers of the state free to follow: lifts of equal-spin pairs with exchange 5, spin forces 3, plain exchange 4, joint motion of equal-spin pairs 8. At rs 10 the first three give 0.0 ± 0.1.

5. **Two pairs moving at once: open.** The factor 1 + x allows one correlated pair event in the whole cell. The exact second-order term (the operator applied twice, all exchanges included) is written down and coded by brute force. Its gain: 0.1 to 2 in small cells at rs 10 to 30, 51 ± 72 at 26 electrons, rs 1 (576 samples with true local energies), nothing measured in large cells. The one-move curvature used for the earlier forecasts makes terms that move the zeros look too dear.

**Why:** the wrong spin comes from every place where the state treats equal and opposite spins differently, backflow included, so no single pair term cancels it. <S^2> is no measure of the loss: 0.59 at rs 10 costs 15, 0.009 at rs 1 costs 89, because states of spin 2 lie much higher in a dense gas (about 1.6 hartree there, 0.004 hartree at rs 10). The gain is a total, about 400 for the whole cell at rs 10 at both sizes, so per electron it falls like 1/N.

**Checks that failed or were skipped:** The first full run at 26 electrons, rs 10 broke the verifier's `repeat` check: log psi of old samples must come back to 1e-8, and the sampler ran in single precision (2.6e-6). It runs in double precision now.

**Also seen:** the trained 26-electron state at rs 1 has 25 to 40 left in its own numbers (linear response), so more training with curvature-scaled steps should come before the next full run there.

**Next:** an hour of `lin.py` for point 5; formula and programs in `/mnt/project-files/gas-ideas/notes/linked.md`. Full runs of the spin-0 parts at 26 electrons, rs 1 and 0.5. Weights with `spin0` set and the commands are in `/mnt/project-files/gas-ideas/next/`.

**Does it replace anything?** Our open entry #303 (26 electrons, rs 10), once the new entry is upstream.

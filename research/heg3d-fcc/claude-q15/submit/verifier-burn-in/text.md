electron gas: burn in until the electrons have covered their spacing

Before: the electron-gas sampler burns in for 2,000 all-electron moves (20 N above 100 electrons) at every density. At low density the tuned step is a small part of the electron spacing, 1.5 % for 64 electrons in 3D at rs = 100. Crystal states, whose electrons start from uniform random positions and have to find their lattice sites, are not settled by then. Both of our full runs of `HEG3D/bcc_64_P_32_32_100` fail the thermalisation gate for this reason, although their energies are right.

After: the burn-in goes on until it is four times the number of moves a random walk of the tuned step needs to cover the electron spacing, (spacing / step)² / dim. It stays between `n_burn` and 10 `n_burn`. Both runs pass.

| Instance | Seed | Burn-in, before → after | Geweke z, before → after (limit 3) | Energy per electron, before → after (µHa) | Qualified, before → after |
|---|---|---|---|---|---|
| HEG3D/bcc_64_P_32_32_100 | 1332866892 | 2,000 → 6,300 | -4.95 → -0.16 | -7676.41 ± 0.19 → -7676.06 ± 0.19 | no → yes |
| HEG3D/bcc_64_P_32_32_100 | 3541100228 | 2,000 → 6,400 | -3.44 → +0.32 | -7676.38 ± 0.20 → -7676.03 ± 0.20 | no → yes |
| HEG3D/bcc_64_P_32_32_80 | 422143289 | 2,000 → 5,400 | +3.79 → +2.00 | -9417.75 ± 0.36 → -9417.76 ± 0.36 | no → yes |
| HEG3D/bcc_64_P_32_32_90 | 3436157591 | 2,000 → 5,950 | -1.96 → +1.51 | -8455.47 ± 0.24 → -8455.19 ± 0.24 | yes → yes |
| HEG2D/square_21_P_21_0_40 | 1163002682 | 2,000 → 2,000 | +0.58 → +0.58 | -24496.55 ± 0.58, every digit the same | yes → yes |

The rs = 100 rows were measured on the state that Open Problems #156 held until December 24. Its present state behaves the same way: seeds 1332866892 and 3541100228 fail with z = -3.53 and -3.18, and the first passes with this change (-0.84). So all four of our unchanged runs at rs = 100 fail, and repeating them with new seeds is unlikely to help.

How: `burn_moves()` computes the number from the current step, and the loop in `collect()` asks it after every 50 moves. The scorecard now records the moves that were made. Where 2,000 moves are enough already, a seed gives the same numbers as before. In our runs that is every cell with up to 42 electrons at rs = 20 or below. The longest burn-in we expect adds about 13 % to the sampling time. The upper limit is there for a state that accepts nothing, because its step goes to zero.

**Relation to #5 and #6.** This is a different problem from issue #5. That one is about chains caught in tight clusters of low weight, and #6 offers an optional redraw of the whole configuration for it. Here the chains are not caught; they are on their way to the crystal and need more moves. The redraw can't shorten that, because a random configuration is almost never accepted in place of a nearly ordered one. With `--heg-burnin-refresh`, 1 of 4,992 proposals was accepted in each rs = 100 run and 4 in the rs = 80 run. Both rs = 100 runs still fail (Geweke z -3.97 and -4.08). The rs = 80 run passes (+1.28), but with four redraws among 128 chains that is probably the changed random sequence: without any change, three of our four seeds at rs = 80 pass. The two changes can both go in. They meet in the burn-in loop of `collect()`, and we'll rebase whichever comes second.

The factor of four: in the two failing runs the energy settles with a time constant of about 700 moves after the burn-in, and the last trace of it is gone about 1,500 moves in, 3,500 in all. The rule gives 6,300.

`test_burn_in_covers_the_electron_spacing` checks the rule and that `collect()` follows it. The other fast tests in `tests/test_continuum.py` pass.

These runs used our own compiled log psi and Laplacian on a CPU in place of the state's JAX function. The random numbers, burn-in, statistics and gates are the verifier's.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
